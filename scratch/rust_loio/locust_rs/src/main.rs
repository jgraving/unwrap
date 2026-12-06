//! Hand-transpiled (LLM-written, alchemize-style) Rust logp + gradient for the
//! locust density x order hierarchical von Mises model, sampled with nuts-rs
//! (the NUTS engine inside nutpie).
//!
//! Parameter vector (unconstrained, PyMC value-var order):
//!   0  Intercept_circular__      (mu intercept, circular transform)
//!   1..4  mu slopes: t_density, t_order, t_density:t_order
//!   4  kappa_Intercept
//!   5..8  kappa slopes
//!   8  kappa_1|animal_id_sigma_log_exp_m1__   (sigma = softplus(u))
//!   9..9+G  kappa_1|animal_id_offset
use std::{collections::HashMap, io::Write, sync::Arc, time::Instant};

use anyhow::Result;
use nuts_rs::{
    Chain, CpuLogpFunc, CpuMath, CpuMathError, DiagGradNutsSettings, LowRankNutsSettings, LogpError, Settings, Storable,
};
use nuts_storable::HasDims;
use rand::{SeedableRng, rngs::SmallRng};
use rand::RngExt;
use thiserror::Error;

const L2P: f64 = 1.8378770664093453; // ln(2 pi)
const HALF_L2P: f64 = 0.9189385332046727;

#[derive(Debug, Error)]
pub enum SampleError {
    #[error("Recoverable: {0}")]
    Recoverable(String),
}
impl LogpError for SampleError {
    fn is_recoverable(&self) -> bool {
        true
    }
}

#[derive(Storable, Clone)]
pub struct Draw {
    #[storable(dims("param"))]
    pub parameters: Vec<f64>,
}

/// (ln I0(x), I1(x)/I0(x)) for x >= 0.
#[inline]
pub fn log_i0_ratio(x: f64) -> (f64, f64) {
    if x < 20.0 {
        let t = 0.25 * x * x;
        let (mut s0, mut s1, mut t0, mut t1) = (1.0f64, 1.0f64, 1.0f64, 1.0f64);
        let mut k = 1.0f64;
        loop {
            t0 *= t / (k * k);
            t1 *= t / (k * (k + 1.0));
            s0 += t0;
            s1 += t1;
            if t0 < 1e-17 * s0 {
                break;
            }
            k += 1.0;
        }
        (s0.ln(), 0.5 * x * s1 / s0)
    } else {
        let (mut s0, mut s1, mut t0, mut t1) = (1.0f64, 1.0f64, 1.0f64, 1.0f64);
        let inv8x = 1.0 / (8.0 * x);
        for k in 1..40 {
            let kf = k as f64;
            let o = (2.0 * kf - 1.0) * (2.0 * kf - 1.0);
            let n0 = -(0.0 - o) * inv8x / kf;
            let n1 = -(4.0 - o) * inv8x / kf;
            let nt0 = t0 * n0;
            if nt0.abs() > t0.abs() {
                break;
            }
            t0 = nt0;
            t1 *= n1;
            s0 += t0;
            s1 += t1;
            if t0.abs() < 1e-17 {
                break;
            }
        }
        (x - 0.5 * (2.0 * std::f64::consts::PI * x).ln() + s0.ln(), s1 / s0)
    }
}

#[inline]
fn softplus(x: f64) -> f64 {
    if x > 30.0 { x } else { x.exp().ln_1p() }
}
#[inline]
fn sigmoid(x: f64) -> f64 {
    1.0 / (1.0 + (-x).exp())
}

pub struct Data {
    // per-observation (holdout removed)
    y: Vec<f64>,
    g: Vec<usize>,
    xc: Vec<[f64; 3]>,
    // per-animal sufficient statistics (holdout has n = 0)
    n: Vec<f64>,
    c: Vec<f64>,
    s: Vec<f64>,
    xa: Vec<[f64; 3]>,
    active: Vec<usize>,
    n_groups: usize,
}

impl Data {
    fn load(path: &str, holdout: i64, mask: [f64; 3]) -> Result<Data> {
        let bytes = std::fs::read(path)?;
        let f: Vec<f64> = bytes
            .chunks_exact(8)
            .map(|b| f64::from_le_bytes(b.try_into().unwrap()))
            .collect();
        let n_obs = f[0] as usize;
        let n_groups = f[1] as usize;
        let y_all = &f[2..2 + n_obs];
        let g_all = &f[2 + n_obs..2 + 2 * n_obs];
        let x_all = &f[2 + 2 * n_obs..2 + 5 * n_obs];
        let mut d = Data {
            y: vec![],
            g: vec![],
            xc: vec![],
            n: vec![0.0; n_groups],
            c: vec![0.0; n_groups],
            s: vec![0.0; n_groups],
            xa: vec![[0.0; 3]; n_groups],
            active: vec![],
            n_groups,
        };
        for j in 0..n_obs {
            let gj = g_all[j] as usize;
            let xj = [x_all[3 * j] * mask[0], x_all[3 * j + 1] * mask[1], x_all[3 * j + 2] * mask[2]];
            d.xa[gj] = xj;
            if gj as i64 == holdout {
                continue;
            }
            d.y.push(y_all[j]);
            d.g.push(gj);
            d.xc.push(xj);
            d.n[gj] += 1.0;
            d.c[gj] += y_all[j].cos();
            d.s[gj] += y_all[j].sin();
        }
        d.active = (0..n_groups).filter(|&i| d.n[i] > 0.0).collect();
        Ok(d)
    }
}

#[derive(Clone)]
pub struct LocustLogp {
    data: Arc<Data>,
    suff: bool,
    pub group_bessel: bool,
    // scratch
    eta_k: Vec<f64>,
    gk: Vec<(f64, f64, f64, f64)>,
}

impl HasDims for LocustLogp {
    fn dim_sizes(&self) -> HashMap<String, u64> {
        HashMap::from([("param".to_string(), (9 + self.data.n_groups) as u64)])
    }
}

#[inline]
fn norm_lp(x: f64, m: f64, s: f64) -> (f64, f64) {
    let z = (x - m) / s;
    (-0.5 * z * z - s.ln() - HALF_L2P, -z / s)
}

impl LocustLogp {
    pub fn new(data: Arc<Data>, suff: bool) -> Self {
        let g = data.n_groups;
        Self { data, suff, group_bessel: false, eta_k: vec![0.0; g], gk: vec![(0.0, 0.0, 0.0, 0.0); g] }
    }
}

impl CpuLogpFunc for LocustLogp {
    type LogpError = SampleError;
    type FlowParameters = ();
    type ExpandedVector = Draw;

    fn dim(&self) -> usize {
        9 + self.data.n_groups
    }

    fn logp(&mut self, p: &[f64], grad: &mut [f64]) -> Result<f64, SampleError> {
        let d = &*self.data;
        grad.fill(0.0);
        let mut lp = 0.0;
        // --- priors
        // Intercept ~ VonMises(0, 3), circular transform (jacobian 0)
        let b0 = p[0].sin().atan2(p[0].cos());
        let (li0_3, _) = log_i0_ratio(3.0);
        lp += 3.0 * b0.cos() - L2P - li0_3;
        grad[0] += -3.0 * b0.sin();
        let sds = [
            (1, 0.0, 0.5 * std::f64::consts::PI),
            (2, 0.0, 0.5 * std::f64::consts::PI),
            (3, 0.0, 0.25 * std::f64::consts::PI),
            (4, 2.0f64.exp_m1().ln(), 0.5),
            (5, 0.0, 0.6),
            (6, 0.0, 0.6),
            (7, 0.0, 0.4),
        ];
        for (i, m, s) in sds {
            let (l, g) = norm_lp(p[i], m, s);
            lp += l;
            grad[i] += g;
        }
        // sigma = softplus(u) ~ Normal(log(expm1(1)), 0.3) + log-jacobian log(sigmoid(u))
        let u = p[8];
        let sig = softplus(u);
        let dsig = sigmoid(u);
        let (l, g) = norm_lp(sig, 1.0f64.exp_m1().ln(), 0.3);
        lp += l - softplus(-u);
        grad[8] += g * dsig + sigmoid(-u);
        let off = &p[9..];
        for i in 0..d.n_groups {
            lp += -0.5 * off[i] * off[i] - HALF_L2P;
            grad[9 + i] = -off[i];
        }
        // --- likelihood
        let (b1, b2, b3) = (p[1], p[2], p[3]);
        let (a0, a1, a2, a3) = (p[4], p[5], p[6], p[7]);
        let mut g_sig = 0.0;
        let mut gb = [0.0f64; 4];
        let mut ga = [0.0f64; 4];
        if self.suff {
            for &i in &d.active {
                let x = d.xa[i];
                let mu = b0 + b1 * x[0] + b2 * x[1] + b3 * x[2];
                let eta = a0 + a1 * x[0] + a2 * x[1] + a3 * x[2] + sig * off[i];
                let k = softplus(eta);
                let (li0, ratio) = log_i0_ratio(k);
                let (sm, cm) = mu.sin_cos();
                let r = d.c[i] * cm + d.s[i] * sm;
                lp += k * r - d.n[i] * (L2P + li0);
                let dmu = k * (d.s[i] * cm - d.c[i] * sm);
                let deta = (r - d.n[i] * ratio) * sigmoid(eta);
                gb[0] += dmu;
                gb[1] += dmu * x[0];
                gb[2] += dmu * x[1];
                gb[3] += dmu * x[2];
                ga[0] += deta;
                ga[1] += deta * x[0];
                ga[2] += deta * x[1];
                ga[3] += deta * x[2];
                grad[9 + i] += deta * sig;
                g_sig += deta * off[i];
            }
        } else {
            // faithful per-observation transpile of the PyTensor graph
            for i in 0..d.n_groups {
                self.eta_k[i] = sig * off[i];
            }
            if self.group_bessel {
            // per-observation cos loop, Bessel/softplus hoisted to one per animal
            for i in 0..d.n_groups {
                let x = d.xa[i];
                let eta = a0 + a1 * x[0] + a2 * x[1] + a3 * x[2] + sig * off[i];
                let k = softplus(eta);
                let (li0, ratio) = log_i0_ratio(k);
                self.gk[i] = (k, li0, ratio, sigmoid(eta));
            }
            let mut deta_g = vec![0.0f64; d.n_groups];
            for j in 0..d.y.len() {
                let x = d.xc[j];
                let gi = d.g[j];
                let (k, li0, ratio, _) = self.gk[gi];
                let mu = b0 + b1 * x[0] + b2 * x[1] + b3 * x[2];
                let (sd, cd) = (d.y[j] - mu).sin_cos();
                lp += k * cd - L2P - li0;
                let dmu = k * sd;
                gb[0] += dmu;
                gb[1] += dmu * x[0];
                gb[2] += dmu * x[1];
                gb[3] += dmu * x[2];
                deta_g[gi] += cd - ratio;
            }
            for i in 0..d.n_groups {
                let x = d.xa[i];
                let deta = deta_g[i] * self.gk[i].3;
                ga[0] += deta;
                ga[1] += deta * x[0];
                ga[2] += deta * x[1];
                ga[3] += deta * x[2];
                grad[9 + i] += deta * sig;
                g_sig += deta * off[i];
            }
            } else {
            for j in 0..d.y.len() {
                let x = d.xc[j];
                let gi = d.g[j];
                let mu = b0 + b1 * x[0] + b2 * x[1] + b3 * x[2];
                let eta = a0 + a1 * x[0] + a2 * x[1] + a3 * x[2] + self.eta_k[gi];
                let k = softplus(eta);
                let (li0, ratio) = log_i0_ratio(k);
                let (sd, cd) = (d.y[j] - mu).sin_cos();
                lp += k * cd - L2P - li0;
                let dmu = k * sd;
                let deta = (cd - ratio) * sigmoid(eta);
                gb[0] += dmu;
                gb[1] += dmu * x[0];
                gb[2] += dmu * x[1];
                gb[3] += dmu * x[2];
                ga[0] += deta;
                ga[1] += deta * x[0];
                ga[2] += deta * x[1];
                ga[3] += deta * x[2];
                grad[9 + gi] += deta * sig;
                g_sig += deta * off[gi];
            }
        }
        }
        for q in 0..4 {
            grad[q] += gb[q];
            grad[4 + q] += ga[q];
        }
        grad[8] += g_sig * dsig;
        if !lp.is_finite() {
            return Err(SampleError::Recoverable("non-finite logp".into()));
        }
        Ok(lp)
    }

    fn expand_vector<R: rand::Rng + ?Sized>(
        &mut self,
        _rng: &mut R,
        array: &[f64],
    ) -> Result<Draw, CpuMathError> {
        Ok(Draw { parameters: array.to_vec() })
    }
}

fn main() -> Result<()> {
    let a: Vec<String> = std::env::args().collect();
    let cmd = a[1].as_str();
    let data_path = &a[2];
    let suff = a[3] == "suff";
    let gb_mode = a[3] == "obsg";
    let holdout: i64 = a[4].parse()?;
    // optional column mask (e.g. "110" = Density + Order): a masked coefficient
    // drops out of the likelihood and is sampled from its prior only.
    let mut mask = [1.0f64; 3];
    if let Ok(m) = std::env::var("LOCUST_MASK") {
        for (i, ch) in m.chars().take(3).enumerate() {
            mask[i] = if ch == '1' { 1.0 } else { 0.0 };
        }
    }
    let data = Arc::new(Data::load(data_path, holdout, mask)?);
    let mut f = LocustLogp::new(data.clone(), suff);
    f.group_bessel = gb_mode;
    let dim = f.dim();

    match cmd {
        "validate" => {
            // points file: per point, three lines: x..., logp, grad...
            let txt = std::fs::read_to_string(&a[5])?;
            let lines: Vec<Vec<f64>> = txt
                .lines()
                .map(|l| l.split_whitespace().map(|v| v.parse().unwrap()).collect())
                .collect();
            for chunk in lines.chunks(3) {
                let mut g = vec![0.0; dim];
                let lp = f.logp(&chunk[0], &mut g)?;
                let gerr = g
                    .iter()
                    .zip(&chunk[2])
                    .map(|(x, y)| (x - y).abs() / (1.0 + y.abs()))
                    .fold(0.0, f64::max);
                println!(
                    "logp rust {:.10} pymc {:.10} |dlogp|={:.2e} max rel grad err={:.2e}",
                    lp,
                    chunk[1][0],
                    (lp - chunk[1][0]).abs(),
                    gerr
                );
            }
        }
        "bench" => {
            let n: usize = a[5].parse()?;
            let mut g = vec![0.0; dim];
            let mut x = vec![0.0; dim];
            x[4] = 1.85;
            let t = Instant::now();
            let mut acc = 0.0;
            for i in 0..n {
                x[0] = (i as f64) * 1e-6;
                acc += f.logp(&x, &mut g)?;
            }
            let us = t.elapsed().as_secs_f64() * 1e6 / n as f64;
            println!("{{\"us_per_eval\": {us:.3}, \"acc\": {acc}}}");
        }
        "sample" => {
            let tune: u64 = a[5].parse()?;
            let draws: u64 = a[6].parse()?;
            let chains: usize = a[7].parse()?;
            let seed: u64 = a[8].parse()?;
            let target: f64 = a[9].parse()?;
            let out = &a[10];
            fn run_chains<S: Settings>(settings: S, data: Arc<Data>, suff: bool, gb_mode: bool, dim: usize, tune: u64, draws: u64, chains: usize, seed: u64) -> Vec<std::thread::JoinHandle<Result<(Vec<f64>, u64, u64)>>> {
                (0..chains)
                .map(|c| {
                    let data = data.clone();
                    std::thread::spawn(move || -> Result<(Vec<f64>, u64, u64)> {
                        let mut rng = SmallRng::seed_from_u64(seed.wrapping_mul(1000) + c as u64);
                        let mut lf = LocustLogp::new(data, suff);
                        lf.group_bessel = gb_mode;
                        let math = CpuMath::new(lf);
                        let mut chain = settings.new_chain(c as u64, math, &mut rng);
                        let mut init = vec![0.0; dim];
                        for v in init.iter_mut() {
                            *v = rng.random_range(-0.5..0.5);
                        }
                        init[4] += 2.0f64.exp_m1().ln();
                        init[8] += 1.0f64.exp_m1().ln();
                        chain.set_position(&init)?;
                        let mut out = Vec::with_capacity(draws as usize * dim);
                        let (mut div, mut steps) = (0u64, 0u64);
                        for _ in 0..(tune + draws) {
                            let (pos, prog) = chain.draw()?;
                            steps += prog.num_steps;
                            if !prog.tuning {
                                out.extend_from_slice(&pos);
                                div += prog.diverging as u64;
                            }
                        }
                        Ok((out, div, steps))
                    })
                })
                .collect()
            }
            let t0 = Instant::now();
            let handles = if std::env::var("LOCUST_LOWRANK").map(|v| v == "1").unwrap_or(false) {
                let mut st = LowRankNutsSettings::default();
                st.num_tune = tune; st.num_draws = draws; st.num_chains = chains; st.seed = seed;
                st.adapt_options.step_size_settings.target_accept = target;
                run_chains(st, data.clone(), suff, gb_mode, dim, tune, draws, chains, seed)
            } else {
                let mut st = DiagGradNutsSettings::default();
                st.num_tune = tune; st.num_draws = draws; st.num_chains = chains; st.seed = seed;
                st.adapt_options.step_size_settings.target_accept = target;
                run_chains(st, data.clone(), suff, gb_mode, dim, tune, draws, chains, seed)
            };
            let mut file = std::fs::File::create(out)?;
            let (mut divs, mut steps) = (vec![], 0u64);
            for h in handles {
                let (o, d, s) = h.join().unwrap()?;
                for v in o {
                    file.write_all(&v.to_le_bytes())?;
                }
                divs.push(d);
                steps += s;
            }
            let el = t0.elapsed().as_secs_f64();
            println!(
                "{{\"seconds\": {el:.3}, \"dim\": {dim}, \"divergences\": {divs:?}, \"grad_evals\": {steps}}}"
            );
        }
        _ => anyhow::bail!("unknown command"),
    }
    Ok(())
}
