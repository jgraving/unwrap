"""cmp.py KEY : od_sp od_log beetles_sp beetles beetlesw dec_sp dec bats_sp bats batsw -> out/s_KEY.pkl"""
import os
import sys, pickle, glob, numpy as np, pandas as pd, arviz as az
import lk
from unwrap.circular import linear_hdi, circular_summary
from unwrap.inference import loo_group_marginal, GroupEffect
from scipy.special import i0e as _i0, i1e as _i1
A = lambda k: _i1(k)/_i0(k)
key = sys.argv[1]; log = not key.endswith("_sp"); study = key.split("_")[0].rstrip("w2").replace("beetleswide", "beetles")
inv = np.exp if log else (lambda e: np.logaddexp(0, e)); link = "exp" if log else "softplus"
r = {"key": key}; rows = []
def add(name, x, deg=False):
    x = np.asarray(x, float).ravel()
    if deg:
        c = np.angle(np.exp(1j*x).mean()); d = np.degrees(np.angle(np.exp(1j*(x-c)))); lo, hi = linear_hdi(d, .9); m = np.degrees(c); rows.append((name, m, m+lo, m+hi))
    else: rows.append((name, x.mean(), *linear_hdi(x, .9)))
def thin(i, n): return i.isel(draw=slice(None, None, n))
F = lambda i, n: i.posterior[n].stack(s=("chain", "draw")).transpose("s", ...).values
def gate(i, circ, names=None, drop=()):
    v = [x for x in i.posterior.data_vars if x not in drop and (names is None or x in names)]
    s = circular_summary(i, var_names=v, circ_var_names=[c for c in circ if c in v]).astype(float)
    g = dict(div=int(i.sample_stats.diverging.sum()), rhat=s.r_hat.max(), rhat_p=s.r_hat.idxmax(), bulk=s.ess_bulk.min(), bulk_p=s.ess_bulk.idxmin(), tail=s.ess_tail.min(), tail_p=s.ess_tail.idxmin())
    g["passed"] = g["div"] == 0 and g["rhat"] <= 1.01 and min(g["bulk"], g["tail"]) >= 400
    r["gate"] = g; print(g, flush=True)
if study == "od":
    from locust_marching import fit, models
    if log: m, df = lk.od(); f = lk.OUT+"od.nc"
    else: df = fit.load_steps(); m = models.hierarchical_model(df, "t_density * t_order"); f = "WORK/priors/out/locust_4.nc"
    i = fit.uncentre_intercepts(m, az.from_netcdf(f)); gate(i, ["Intercept"])
    for v in i.posterior.data_vars:
        if i.posterior[v].ndim == 2: add(v, F(i, v), deg=(v == "Intercept"))
    P = lambda n, d, o, p="": F(i, p+"t_density")*d+F(i, p+"t_order")*o+F(i, p+"t_density:t_order")*d*o+F(i, p+"Intercept")
    K = {(d, o): inv(P(0, d, o, "kappa_")) for d in (-1, 1) for o in (-1, 1)}
    K0 = {o: inv(P(0, 0, o, "kappa_")) for o in (-1, 1)}; Kd = {d: inv(P(0, d, 0, "kappa_")) for d in (-1, 1)}
    al = {q: A(K[q])*np.cos(P(0, *q)) for q in K}
    for (d, o), k in K.items(): add(f"kappa, density {1 if d<0 else 64}, order {0 if o<0 else 1}", k); add(f"alignment, density {1 if d<0 else 64}, order {0 if o<0 else 1}", al[(d, o)])
    add("kappa: order 1 minus 0, middle density", K0[1]-K0[-1]); add("kappa: density 64 minus 1, middle order", Kd[1]-Kd[-1])
    add("kappa: order effect at density 64 minus at 1", (K[1, 1]-K[1, -1])-(K[-1, 1]-K[-1, -1]))
    add("alignment: density 64 minus 1, at order 1", al[1, 1]-al[-1, 1]); add("alignment: density 64 minus 1, at order 0", al[1, -1]-al[-1, -1])
    add("alignment: order effect at density 64 minus at 1", (al[1, 1]-al[1, -1])-(al[-1, 1]-al[-1, -1]))
    x, z = df.t_density.to_numpy(float), df.t_order.to_numpy(float)
    lin = lambda p: F(i, p+"Intercept")[:, None]+F(i, p+"t_density")[:, None]*x+F(i, p+"t_order")[:, None]*z+F(i, p+"t_density:t_order")[:, None]*x*z
    res = dict(idata=i, group=df.animal_id.astype(str).to_numpy(), mu=lin(""), eta=lin("kappa_"), y=df.y.to_numpy(float), concentration_sigma="kappa_1|animal_id_sigma", kappa_link=link)
elif study == "beetles":
    from beetle_light_pollution import fit, data, posthoc as ph
    df = data.load_beetle_model_table()
    i = az.from_netcdf(lk.OUT+key+".nc") if log or key == "beetleswide_sp" else fit.load_pinned(fit.TREATMENT, meta=fit.treatment_meta(), data=df[fit.TREATMENT_COLUMNS])
    gate(i, ["on", "off:Individual", "on|Individual"]); po = i.posterior
    for v in po.data_vars:
        if po[v].ndim == 2: add(v, F(i, v), deg=(v == "on"))
    a0, a1 = F(i, "kappa_Intercept"), F(i, "kappa_Light"); o0, o1 = [F(i, f"kappa_{q}|Individual") for q in ("1", "Light")]
    k0, k1 = inv(a0), inv(a0+a1); add("kappa, light off", k0); add("kappa, light on", k1); add("kappa, on minus off", k1-k0); add("mean resultant length, on minus off", A(k1)-A(k0))
    b0, b1 = A(inv(a0[:, None]+o0)), A(inv((a0+a1)[:, None]+o0+o1)); add("within-beetle resultant length averaged over beetles, off", b0.mean(1)); add("same, on", b1.mean(1)); add("same, on minus off", (b1-b0).mean(1))
    ag = ph.between_agreement(po); add("between-beetle agreement, off", ag[0]); add("between-beetle agreement, on", ag[1]); add("between-beetle agreement, on minus off", ag[1]-ag[0])
    if log:
        am = ph._array_module
        def am2(b): xp, li, sp, lse = am(b); return xp, li, xp.exp, lse
        ph._array_module = am2
    res = None; loo = ph.loio_light(i, df)
elif study == "dec":
    from locust_decision import fit, posthoc as ph
    df = fit.load_steps(); i = az.from_netcdf(lk.OUT+key+".nc") if log else fit.load_pinned("bimodal")
    un = [v for v in i.posterior.data_vars if "_unsorted" in v or v == "weights_logit_pop"]; gate(i, ["mu_pop", "mu"], drop=un)
    s = {v: F(i, v) for v in ("mu_pop", "kappa_pop", "kappa_sigma", "weights_pop", "mu_kappa")}
    for c, l in ((0, "left"), (1, "right")):
        add(f"{l} mode (deg)", s["mu_pop"][:, c], deg=True)
        for v in ("kappa_pop", "kappa_sigma", "weights_pop", "mu_kappa"): add(f"{v}, {l}", s[v][:, c])
    add("angle between modes (deg)", s["mu_pop"][:, 1]-s["mu_pop"][:, 0], deg=True); add("kappa_pop, right minus left", s["kappa_pop"][:, 1]-s["kappa_pop"][:, 0]); add("logit_sigma", F(i, "logit_sigma"))
    n = len(df); i = thin(i, int(os.environ.get("THIN", 2))); S = i.posterior.sizes["chain"]*i.posterior.sizes["draw"]
    B = lambda v: np.broadcast_to(F(i, v)[:, None, :], (S, n, 2))
    w = np.zeros((S, n, 2)); w[..., 0] = F(i, "weights_logit_pop")[:, None]
    mk, ks = F(i, "mu_kappa_unsorted"), F(i, "kappa_sigma_unsorted")
    ef = [GroupEffect("mu", c, kappa=mk[:, c]) for c in (0, 1)]+[GroupEffect("kappa", c, sigma=ks[:, c]) for c in (0, 1)]+[GroupEffect("weight", 0, sigma=F(i, "logit_sigma"))]
    res = dict(idata=i, group=df.animal_id.astype(str).to_numpy(), mu=B("mu_pop_unsorted"), eta=B("kappa_log_pop_unsorted"), weight_eta=w, uniform=False, effects=ef, y=df.direction.to_numpy(float), kappa_link=link, n_qmc=int(os.environ.get("QMC", 8192)), backend="jax")
else:
    from bat_homing import models, fit
    from bat_homing.summaries import VMU_ANGULAR_VARS, VMU_CHECK_VARS
    df = pd.read_pickle(lk.OUT+"bat_table.pkl"); i = az.from_netcdf(lk.OUT+key+".nc" if log else glob.glob("WORK/link-check/bat_softplus/*.nc")[0]); gate(i, list(VMU_ANGULAR_VARS), names=list(VMU_CHECK_VARS))
    tag, tr, lev = models.indices(df); T = len(lev); names = df.drop_duplicates("treatment").set_index("treatment")["treatmentName"].to_dict() if "treatmentName" in df else {}
    lab = [str(names.get(l, l)) for l in lev]; print(lab)
    for v in ("mu0",): add(v+" (deg)", F(i, v), deg=True)
    for v in ("mu_tag_kappa", "eta_kappa0", "sigma_kappa_tag", "logit_p0", "sigma_p_tag"): add(v, F(i, v))
    for t in range(T-1):
        add(f"direction shift (deg), {lab[t+1]}", F(i, "mu_treat")[:, t], deg=True)
        for v in ("kappa_treat", "beta_treat"): add(f"{v}, {lab[t+1]}", F(i, v)[:, t])
    # a new bat, as treatment_new_bat_average, with contrasts against control
    j = thin(i, 8); rng = np.random.default_rng(123); g = lambda v: F(j, v); S = g("mu0").size; M = 500
    c = lambda v: np.c_[np.zeros(S), g(v)]
    mn = np.stack([rng.vonmises(0, k, M) for k in g("mu_tag_kappa")]); zk, zp = rng.standard_normal((2, S, M)); from scipy.special import i0e, expit
    Q = {}
    for t in range(T):
        mu = g("mu0")[:, None]+c("mu_treat")[:, [t]]+mn; k = inv(g("eta_kappa0")[:, None]+c("kappa_treat")[:, [t]]+zk*g("sigma_kappa_tag")[:, None]); p = expit(g("logit_p0")[:, None]+c("beta_treat")[:, [t]]+zp*g("sigma_p_tag")[:, None])
        Q[t] = {"new bat: weight": p.mean(1), "new bat: kappa": k.mean(1), "new bat: density at goal": (p*np.exp(k*(np.cos(mu)-1))/(2*np.pi*i0e(k))+(1-p)/(2*np.pi)).mean(1), "new bat: alignment": (p*A(k)*np.cos(mu)).mean(1)}
        for q, x in Q[t].items():
            add(f"{q}, {lab[t]}", x)
            if t: add(f"{q}, {lab[t]} minus {lab[0]}", x-Q[0][q])
    n = len(df); i = thin(i, int(os.environ.get("THIN", 4))); P = lambda a, b: F(i, a)[:, None]+np.c_[np.zeros(F(i, a).size), F(i, b)][:, tr]
    res = dict(idata=i, group=df.tag.astype(str).to_numpy(), mu=P("mu0", "mu_treat"), eta=P("eta_kappa0", "kappa_treat"), weight_eta=P("logit_p0", "beta_treat"), effects=[GroupEffect("mu", kappa="mu_tag_kappa"), GroupEffect("kappa", sigma="sigma_kappa_tag"), GroupEffect("weight", sigma="sigma_p_tag")], y=df.HeadingRadians.to_numpy(float), kappa_link=link, backend="jax")
r["tab"] = pd.DataFrame(rows, columns=["q", "mean", "lo", "hi"]); print(r["tab"].round(3).to_string(), flush=True)
pickle.dump(r, open(lk.OUT+f"s_{key}{os.environ.get('SUF','')}.pkl", "wb"))
if res is not None: loo = loo_group_marginal(**res); print("info", {k: v for k, v in (loo.info or {}).items() if np.size(v) < 5})
r["elpd"] = pd.Series(loo.elpd_i, index=np.asarray(loo.groups).astype(str)); r["k"] = pd.Series(loo.pareto_k, index=r["elpd"].index)
print("LOIO", r["elpd"].sum(), "max k", r["k"].max(), "high", r["k"][r["k"] > .7].round(2).to_dict())
pickle.dump(r, open(lk.OUT+f"s_{key}{os.environ.get('SUF','')}.pkl", "wb"))
