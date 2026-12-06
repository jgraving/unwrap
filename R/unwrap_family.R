require(brms)

#set up required Stan functions
#circular modulo in Stan code: wraps angles for reporting and for
#ordering mixture components. The likelihood below does not need it.
modulo_circular_fun = stanvar(scode = "
  real modulo_circular(real y) {
    return y - 2*pi()*floor((y + pi())/(2*pi()));
  }
",
                           block = 'functions')

#custom likelihood with the identity link for mu: the von Mises density
#depends on mu only through cos(y - mu), so mu needs no wrapping
stan_unwrap_fun = stanvar(scode = "
  real unwrap_von_mises_lpdf(real y, real mu, real kappa) {
    return von_mises_lpdf(y | mu, kappa);
  }
  real unwrap_von_mises_rng(real mu, real kappa) {
    return von_mises_rng(mu, kappa);
  }
",
                          block = 'functions') 
#define the custom family
unwrap_von_mises = custom_family(
  name = "unwrap_von_mises",
  dpars = c("mu",
            "kappa"),
  links = c('identity',#identity link: the periodic likelihood wraps mu
            "softplus"), 
  lb = c(NA,#mu is unbounded on the real line
         0),
  ub = c(NA,#mu is unbounded on the real line
         NA),
  type = "real",#takes continuous response data
)
