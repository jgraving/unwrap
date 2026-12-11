
# Circular plotting, simulation and R-hat helpers.
#
# Part of the unwrap R package (library(unwrap)). The file can also be
# source()d after library(circular) and library(brms), as the example
# notebooks do. mod_circular, unwrap_circular, unwrap_circular_median,
# softplus and Rhat_unwrap live in R/unwrap_helpers.R.

# Set up functions --------------------------------------------------------
#function for estimating sd from kappa
#' Circular standard deviation of a von Mises distribution
#'
#' Mardia's circular SD, `sqrt(-2 * log(A1(k)))`, in radians.
#'
#' @param k Concentration (kappa).
#' @param method `"analytical"` (default) or `"simulation"`, which
#'   estimates it from `n` von Mises draws.
#' @param n Number of draws for `method = "simulation"`.
#' @return The circular SD in radians.
#' @examples
#' MardiaSD(2)
#' @export
MardiaSD = function(k,
                    method = 'analytical',
                    n = 1e4)
{
  switch(method,
         simulation = 
           circular::sd.circular(
             circular::rvonmises(n = n, 
                                 mu = circular::circular(pi, # this is directly in the middle of (0,2pi)
                                                         template = 'none'),
                                 kappa = k)
           ),
         analytical = sqrt( -2* log( circular::A1(k))),
         sqrt( -2* log( circular::A1(k)))
  )
}

#estimate normal SD from kappa
#' Linear standard deviation of simulated von Mises angles
#'
#' Simulates `n` von Mises angles centred on `pi` (the middle of
#' `[0, 2*pi)`) and returns their ordinary SD in radians.
#'
#' @param k Concentration (kappa).
#' @param n Number of simulated angles.
#' @return The SD in radians.
#' @export
NormalSD = function(k,
                    n = 1e4)
{
  sd(
    as.numeric(
      circular::rvonmises(n = n, 
                          mu = circular::circular(pi, # this is directly in the middle of (0,2pi)
                                                  template = 'none'),
                          kappa = k)
    )
  )
}

#convert angles to signed angles in (-180, 180)
#' Wrap angles in degrees to (-180, 180]
#'
#' @param x Angles in degrees.
#' @return Signed angles in degrees.
#' @examples
#' Mod360.180(c(190, -270, 360))
#' @export
Mod360.180 = function(x)
{#use atan2 to convert any angle to the range (-180,180)
  deg(
    atan2(y = sin(rad(x)),
          x = cos(rad(x))
    )
  )
}

#degree version
#' Unwrap angles around their circular mean, in degrees
#'
#' Like [unwrap_circular()], but returns the result in degrees.
#'
#' @param x Angles in radians.
#' @return Angles in degrees within 180 of their circular mean.
#' @export
unwrap_circular_deg = function(x)
{
  mux = mean.circular(x = circular(x = x, template = 'none'))
  centx = atan2(y = sin(x - mux),
                x = cos(x  - mux))
  unwrx = centx + mux
  return(deg(unwrx))
}



#generic mean angle simulator
#' Circular mean of a simulated von Mises sample
#'
#' @param n Sample size.
#' @param mu Mean direction, in units `au`.
#' @param kappa Concentration.
#' @param au Angle units passed to [circular::circular()], `"degrees"` by
#'   default.
#' @param ar Rotation, `"clock"` by default.
#' @return The circular mean of `n` von Mises draws, as a `circular`
#'   object.
#' @export
MeanRvm = function(n, #representative sample size
                   mu = circular(0), #mean (defaults to 0rad)
                   kappa, #kappa required
                   au = 'degrees', #units
                   ar = 'clock') #rotation direction
{
  mean.circular(rvonmises(n = n, 
                          mu = circular(mu, units = au, rotation = ar), 
                          kappa = kappa,
                          control.circular = list(units = au, rotation = ar)))
}


#Simulate confidence intervals for a unimodal or bimodal distribution
#fitted to a vector of "angles"
#' Simulated interval for the mean of a von Mises sample
#'
#' Simulates the sampling distribution of the circular mean for a unimodal
#' or bimodal von Mises sample the size of `angles` and returns its
#' quantiles.
#'
#' @param angles Vector of observed angles (only its length is used).
#' @param m1,k1 Primary mean (in `au`) and concentration.
#' @param m2,k2 Secondary mean and concentration (ignored when `m2` is
#'   `NA`).
#' @param w1 Proportion of the sample at the primary mean.
#' @param force_mu If `TRUE`, centre the quantiles on the true mean.
#' @param n Number of simulations.
#' @param au,ar Angle units and rotation, as in [MeanRvm()].
#' @param calc_q If `FALSE`, return the simulated means instead of
#'   quantiles.
#' @param alternative `"one.sided"` (default) or `"two.sided"`.
#' @param interval Interval width.
#' @param speedup_parallel Simulate on a local PSOCK cluster.
#' @return Lower, median and upper quantiles (a list with `m1` and `m2`
#'   for a bimodal sample).
#' @export
CI_vM = function(angles, #vector of angles fitted (used for sample size)
                 m1, #primary mean
                 k1, #primary concentration
                 m2 = NA, #secondary mean (ignored if NULL or NA)
                 k2 = NA, #secondary kappa
                 w1 = 1, #weighting of primary mean
                 force_mu = FALSE, #force median at true mu?
                 n = 1e4, #number of simulations
                 au = 'degrees', 
                 ar = 'clock',
                 calc_q = TRUE,
                 alternative = 'one.sided', #two.sided less conservative
                 interval = 0.95, #confidence interval to calculate
                 speedup_parallel = TRUE
)
{
  if(speedup_parallel) #3x faster
  {
    cl = parallel::makePSOCKcluster(parallel::detectCores()-1)
    parallel::clusterExport(cl = cl, 
                            varlist = c('mean.circular',
                                        'circular',
                                        'rvonmises'),
                            envir = asNamespace('circular')
    )
    parallel::clusterExport(cl = cl, 
                            varlist = c('MeanRvm',
                                        'angles',
                                        'm1',
                                        'k1',
                                        'm2',
                                        'k2',
                                        'w1',
                                        'n',
                                        'au',
                                        'ar'),
                            envir = environment()
    )
    #simulate primary mean
    m1_est = 
      parallel::parSapply(cl = cl,
                          X = 1:n,
                          FUN = function(i)
                          {
                            eval.parent(
                              {
                                MeanRvm(n = round(length(angles)*w1), #estimate number of observations at primary mean
                                        mu = m1, 
                                        kappa = k1,
                                        au = au,
                                        ar = ar)
                              }
                            )
                          },
                          simplify = 'array' #return an array of simulated angles
      )
    if(!is.na(m2)) #if there is a valid secondary mean
    {
      m2_est = 
        parallel::parSapply(cl = cl,
                            X = 1:n,
                            FUN = function(i)
                            {
                              eval.parent(
                                {
                                  MeanRvm(n = round(length(angles)*(1-w1)), #estimate number of observations at secondary mean
                                          mu = m2, 
                                          kappa = k2,
                                          au = au,
                                          ar = ar)
                                }
                              )
                            },
                            simplify = 'array' #return an array of simulated angles
        )
    }
    parallel::stopCluster(cl)
  }else
  { #if not using parallel, use the slower version via replicate()
    m1_est = replicate(n = n, 
                       MeanRvm(n = round(length(angles)*w1), 
                               mu = m1, 
                               kappa = k1,
                               au = au,
                               ar = ar)
    )
    if(!is.na(m2))
    {
      m2_est = replicate(n = n, 
                         MeanRvm(n = round(length(angles)*(1-w1)), 
                                 mu = m2, 
                                 kappa = k2,
                                 au = au,
                                 ar = ar)
      )
    }
  }
  return(
    if(calc_q) #calculate quantiles only if requested
    {
      #either two-sided, symmetrical around mean change
      #or one-sided, from zero change towards mean change
      probs1 = switch(alternative,
                      two.sided = sort(c(c(0,1)+c(1,-1)*(1-interval)/2, 0.5)),
                      one.sided = sort(c(c(0,1)+
                                           (if(Mod360.180(m1)>0) #N.B. quantile.circular counts anticlockwise
                                           {c(1,0)}else
                                           {c(0,-1)}
                                           )*(1-interval), 0.5)),
                      sort(c(c(0,1)+ #default to one-sided
                               (if(Mod360.180(m1)>0)
                               {c(1,0)}else
                               {c(0,-1)}
                               )*(1-interval), 0.5))
      )
      if(is.na(m2))
      {
        if(force_mu)
        {
          Mod360.180(
            quantile( Mod360.180(as.numeric(m1_est) - m1),
                      probs = probs1) + m1
          )
        }else
        {
          Mod360.180(
            quantile.circular(x = circular(x = m1_est,
                                           units = au,
                                           rotation = ar),
                              probs = probs1)
          )
        }
      }else
      {
        probs2 = switch(alternative,
                        two.sided = sort(c(c(0,1)+c(1,-1)*(1-interval)/2, 0.5)),
                        one.sided = sort(c(c(0,1)+
                                             (if(Mod360.180(m2)>0)
                                             {c(1,0)}else
                                             {c(0,-1)}
                                             )*(1-interval), 0.5)),
                        sort(c(c(0,1)+ #default to one-sided
                                 (if(Mod360.180(m2)<0)
                                 {c(1,0)}else
                                 {c(0,-1)}
                                 )*(1-interval), 0.5))
        )
        list(m1 = if(force_mu)
        {
          Mod360.180(
            quantile( Mod360.180(as.numeric(m1_est) - m1),
                      probs = probs1) + m1
          )
        }else
        {
          Mod360.180(
            quantile.circular(x = circular(x = m1_est,
                                           units = au,
                                           rotation = ar),
                              probs = probs1)
          )
        },
        m2 = if(force_mu)
        {
          Mod360.180(
            quantile( Mod360.180(as.numeric(m2_est) - m2),
                      probs = probs2) + m2
          )
        }else
        {
          Mod360.180(
            quantile.circular(x = circular(x = m2_est,
                                           units = au,
                                           rotation = ar),
                              probs = probs2)
          )
        }
        )
      }
    }else
    { #if quantiles not requested, return the simulations (mainly for troubleshooting)
      if(is.na(m2))
      {
        m1_est = 
          sapply(X = m1_est, FUN = Mod360.180)
      }else
      {
        list(
          m1_est = 
            sapply(X = m1_est, FUN = Mod360.180),     
          m2_est = 
            sapply(X = m2_est, FUN = Mod360.180)
        )
      }
    }
  )
}


#' Draw an interval as an arc on a circular plot
#'
#' @param ci_vec Lower, median and upper angles in degrees, as returned by
#'   [CI_vM()] (six values for a bimodal interval).
#' @param col,lwd Line colour and width.
#' @param radius Radius of the arc.
#' @param ... Passed to [graphics::lines()].
#' @return Called for its side effect on the current plot.
#' @export
PlotCI_vM = function(ci_vec,
                     col = 'salmon',
                     lwd = 2,
                     radius = 0.95,
                     ...)#passed to lines()
{
  ci_vec = as.numeric(ci_vec)#remove circular formatting!
  #changed on 20250815, plotting issues near median
  angle_seq1.1 = 
    seq(from = ci_vec[1], #lower
        to = ci_vec[1] +
          Mod360.180(ci_vec[2]-ci_vec[1]), #median
        length.out =1e2/2)
  angle_seq1.2 = 
    seq(from = ci_vec[2], #median
        to = ci_vec[2] +
          Mod360.180(ci_vec[3]-ci_vec[2]) , #upper
        length.out =1e2/2)
  lines(x = radius*sin( rad(angle_seq1.1) ),
        y = radius*cos( rad(angle_seq1.1) ),
        col = col,
        lwd = lwd,
        lend = 'butt',
        ...
  )
  lines(x = radius*sin( rad(angle_seq1.2) ),
        y = radius*cos( rad(angle_seq1.2) ),
        col = col,
        lwd = lwd,
        lend = 'butt',
        ...
  )
  if(!is.na(ci_vec[4]))
  {
    #changed on 20250815
    angle_seq2.1 = 
      seq(from = ci_vec[1+3],
          to = ci_vec[1+3] +
            Mod360.180(ci_vec[2+3]-ci_vec[1+3]),
          length.out =1e2/2)
    
    angle_seq2.2 = 
      seq(from = ci_vec[2+3],
          to = ci_vec[2+3] +
            Mod360.180(ci_vec[3+3]-ci_vec[2+3]) ,
          length.out =1e2/2)
    lines(x = radius*sin( rad(angle_seq2.1) ),
          y = radius*cos( rad(angle_seq2.1) ),
          col = col,
          lwd = lwd,
          lend = 'butt',
          ...)
    lines(x = radius*sin( rad(angle_seq2.2) ),
          y = radius*cos( rad(angle_seq2.2) ),
          col = col,
          lwd = lwd,
          lend = 'butt',
          ...)
  }
}


#' Simulate and plot a von Mises sample with its summaries
#'
#' Draws a sample on a circular plot with its density, mean vector,
#' circular SD and (optionally) a simulated interval for the mean. Used by
#' the `Circular Dataset Structures` R Markdown document.
#'
#' @param k Concentration.
#' @param m Mean direction in degrees.
#' @param ndata Sample size.
#' @param lw Line width.
#' @param calc_ci Add a simulated interval for the mean ([CI_vM()]).
#' @param pcol,mvcol,sdcol,cicol,denscol Colours of the points, mean
#'   vector, SD, interval and density. The defaults read `col_obs`,
#'   `col_rho`, `col_sd` and `col_pdf` from the calling session.
#' @param bins,stack,sep,shrink Passed to [circular::plot.circular()].
#' @param refline Optional reference direction in degrees.
#' @param save_sample Return the simulated sample.
#' @param seed Random seed.
#' @param titleline Margin line of the title.
#' @param ... Passed to [circular::points.circular()].
#' @return The simulated sample if `save_sample = TRUE`.
#' @export
DescriptCplot = function(k,
                         m = 0,#in degrees
                         ndata = 20,
                         lw = 3,
                         calc_ci = FALSE,
                         pcol = col_obs,
                         mvcol = col_rho,
                         sdcol = col_sd,
                         cicol = col_rho,
                         denscol = col_pdf,
                         bins = 360/5-1,
                         stack = TRUE,
                         sep = 0.05,
                         shrink = 1.25,
                         refline = NA,
                         save_sample = FALSE,
                         seed = 20250815,
                         titleline = -5,
                         ...#passed to points.circular
)
{
  #convert mu to circular class
  cm = circular(x = m,
                units = 'degrees',
                rotation = 'clock',
                zero = pi/2)
  #kappa = 0 v. random, make repeatable
  set.seed(seed)
  #generate dataset
  cd = rvonmises(mu = cm,
                 kappa = k,
                 n = ndata)
  #Generate a vector of angles
  ra = seq(from = -pi, to = pi, by = 0.01)
  #plot dataset
  plot.circular(x = circular(NA,
                             units = 'degrees',
                             rotation = 'clock',
                             zero = pi/2),
                stack = stack,
                bins = bins,
                shrink = shrink,
                sep = sep,
                col = pcol,
                axes = FALSE
  )
  #add reference line
  if(!is.na(refline))
  {
    arrows.circular(x = circular(refline,
                                 units = 'degrees',
                                 rotation = 'clock',
                                 zero = pi/2),
                    col = 'gray',
                    length = 0,
                    lend = 'butt',
                    lwd = lw)
  }
  #add probability density
  if(!is.na(denscol))
  {
  lines.circular(x = ra,
                 y = dvonmises(x = circular(ra,
                                            units = 'radians',
                                            rotation = 'clock',
                                            zero = pi),
                               mu = cm,
                               kappa = k)/shrink,
                 col = denscol,
                 lwd = lw)
  }
  points.circular(cd,
                  stack = stack,
                  bins = bins,
                  shrink = shrink,
                  sep = sep,
                  col = pcol,
                  ...
  )
  #add the mean vector
  if(k>0)
  {
    arrows.circular(x = cm,
                    y = A1(k),
                    col = mvcol,
                    lwd = lw,
                    length = 0.1/shrink#,shrink = 1/shrink
    )
  }else
  {
    points(x = 0,
           y = 0, 
           col = mvcol,
           pch = 19,
           lwd = lw)
  }
  #add SD as lines
  if(!is.na(sdcol))
  {
  #estimate Mardia SD
  msd = MardiaSD(k = k)
  arrows.circular(x = cm+circular(deg(msd),
                                  units = 'degrees',
                                  rotation = 'clock',
                                  zero = pi/2),
                  y = 1+5*sep*shrink,
                  col = sdcol,
                  lwd = lw,
                  lty = 3,
                  length = 0)
  arrows.circular(x = cm-circular(deg(msd),
                                  units = 'degrees',
                                  rotation = 'clock',
                                  zero = pi/2),
                  y = 1+5*sep*shrink,
                  col = sdcol,
                  lwd = lw,
                  lty = 3,
                  length = 0)
  }
  if(calc_ci)
  {
  #add CI of the mean
  #calculate vector of estimates
  civ = CI_vM(angles = cd,
              m1 = cm,
              k1 = k,
              alternative = 'two.sided',
              force_mu = if(k == 0 ){TRUE}else{FALSE})
  #plot quantiles of estimates
  PlotCI_vM(ci_vec = civ,
            col = cicol, lwd = lw,
            radius = 1+5*sep*shrink)
  }
  #add a title
  mtext(text = paste0('\u03ba = ', k),
        side = 1,
        line = titleline)
  if(save_sample)
  {return(cd)}
}

#' Circular plot of angles with their mean vector
#'
#' Angles in degrees, clockwise, zero at the top.
#'
#' @param angles Angles in degrees.
#' @param col Colour.
#' @param shrink Passed to [circular::plot.circular()].
#' @param title Title text.
#' @param plot_rho Draw the mean vector.
#' @param side Margin side of the title.
#' @param ... Passed to [circular::plot.circular()].
#' @return Called for its side effect.
#' @export
PCfun = function(angles,
                 col = 'darkblue',
                 shrink = 1.5,
                 title = '',
                 plot_rho = TRUE,
                 side = 1,
                 ...)
{
  ca = circular(x = angles,
                units = 'degrees',
                rotation = 'clock')
  plot.circular(x = ca,
                col = col,
                stack = TRUE,
                bins = 355/5,
                units = 'degrees',
                rotation = 'clock',
                zero = pi/2,
                shrink = shrink,
                ...)
  mtext(text = title,
        side = side,
        line = -2)
  lines(x = c(0,0),
        y = c(-1,1),
        col = 'gray')
  if(plot_rho)
  {
    arrows.circular(x = mean.circular(ca),
                    y = rho.circular(ca),
                    zero = pi/2,
                    rotation = 'clock',
                    col = col,
                    length =0.1)
  }
}


## Modelling functions ---------------------------------------------------


#histograms on a vertical axis
#any data, but plotted as a histogram on a vertical rather than horizontal axis
#' Histogram on a vertical axis
#'
#' @param data Numeric vector.
#' @param breaks Passed to [graphics::hist()].
#' @param ylab,xlab,ylim,main,axes Passed to [graphics::plot()].
#' @param col,border Bar fill and border.
#' @param ... Passed to [graphics::rect()].
#' @return Called for its side effect.
#' @export
VertHist = function(data, # numerical data vector
                    breaks = 1e2,
                    ylab = 'data',
                    xlab = 'density',
                    ylim = NULL,
                    main = '',
                    col = 'gray',
                    border = NA,
                    axes = TRUE,
                    ...)
{
  hst = hist(x = data, # calculate the histogram but don't plot it
             breaks = breaks, # user defined breaks
             plot = FALSE)
  with(hst,
       {
         plot(x = NULL, #open an empty plot
              xlim = c(0, max(density)),
              ylim = if(is.null(ylim)){range(mids)}else{ylim},
              xlab = xlab,
              ylab = ylab,
              main = main,
              axes = axes)
         #plot each bar
         for(i in 1:length(mids))
         {
           rect(xleft = 0,
                xright = density[i],
                ybottom = breaks[i], 
                ytop = breaks[i + 1],
                col = col,
                border = border,
                ...
           )
         }
       }
  )
}


#add contours
#' Filled 2-D density contours of posterior mean vectors
#'
#' @param draws A data frame of posterior draws.
#' @param palette,alpha Passed to [grDevices::hcl.colors()].
#' @param nlevels Number of contour levels.
#' @param x_string,y_string R expressions, evaluated in `draws`, for the
#'   x and y coordinates.
#' @param ngrid Grid size for [MASS::kde2d()].
#' @param cropc Crop the density outside the unit circle.
#' @param denstype `"relative"` (default) or `"normalised"` levels.
#' @return Called for its side effect.
#' @export
Draws2Cont = function(draws,
                      palette = 'Heat 2',
                      nlevels = 20,
                      x_string = 'sin(Intercept)*A1(softplus(Intercept_kappa))',
                      y_string = 'cos(Intercept)*A1(softplus(Intercept_kappa))',
                      alpha = 200/255,
                      ngrid = 25, # defaults to a 25x25 grid
                      cropc = FALSE, #crop region outside circle
                      denstype = 'relative' # 'normalised' or 'relative' (normalised fails to plot low densities)
)
{
  kdc = with(draws,
             {
               MASS::kde2d(x = eval(str2lang(x_string)),
                           y = eval(str2lang(y_string)),
                           n = ngrid)
             }
  )
  if(cropc)
  {
    xy = with(kdc, expand.grid(x = x,y= y))#find coordinates of z variable
    idc = with(xy, x^2+y^2 < 1.0)
    #crop edge of circle
    kdc = within(kdc,
                 {z[!idc] = 0})
  }
  with(kdc,
       {
         .filled.contour(x = x,
                         y = y,
                         z = z,
                         levels = (1:nlevels)*
                           switch(EXPR = denstype,
                                  relative = max(z/nlevels),
                                  normalised = sum(z/nlevels),#warning, fails to plot low densities
                                  max(z/nlevels)
                           ),
                         col = hcl.colors(n = nlevels,
                                          palette = palette,
                                          rev = TRUE,
                                          alpha = alpha)
         )
       }
  )
}


#this would return our kappa estimates back to the original scale
#' Inverse of the softplus link
#'
#' `log(exp(x) - 1)`, which maps a positive value (such as a prior
#' `kappa`) to the predictor scale. The same as
#' `unwrap.link.inverse_softplus` in Python.
#'
#' @param x Positive values.
#' @return Values on the pre-softplus scale.
#' @seealso [softplus()]
#' @examples
#' softplus(inv_softplus(2))
#' @export
inv_softplus = function(x)
{
  log(exp(x)-1) 
}

#TODO replace and archive
#function for credible interval of the intercept
#' Fit the family and return circular quantiles of its coefficients
#'
#' An older interface, kept for the `Circular Dataset Structures` R
#' Markdown document. New code should call [brms::brm()] with
#' [unwrap_von_mises] directly.
#'
#' @param data Data frame with the response `y` (and predictor `x`).
#' @param formula A [brms::bf()] formula.
#' @param est_kappa Return quantiles of `kappa`.
#' @param predictors Whether the model has a predictor `x`.
#' @param return_model Return the fitted model as well.
#' @param interval Interval width.
#' @param prior Priors; defaults are used when `NULL`.
#' @param ... Passed to [brms::brm()].
#' @return A list of quantiles (and the model if requested).
#' @keywords internal
#' @export
CI_unwrap = function(data,
                     formula = bf(y~1),
                     est_kappa = TRUE,
                     predictors = TRUE,
                     return_model = FALSE,
                     interval = 0.95,
                     prior = NULL,
                     ...#passed to brms
)
{
  if(is.null(prior))
  {
    if(predictors)
    {
      prior =  prior('normal(0,pi())', class = 'Intercept', dpar = 'mu') +
        prior('normal(0,pi()/3)', class = 'b', dpar = 'mu') +
        prior('normal(3,3)', class = 'Intercept', dpar = 'kappa')
      prior('normal(0,3)', class = 'b', dpar = 'kappa')
    }else{
      prior =  prior('normal(0,pi())', class = 'Intercept', dpar = 'mu') +
        prior('normal(3,3)', class = 'kappa')
    }
  }
  #set up required inverse link
  softplus = function(x)
  {
    log(exp(x)+1) 
  }
  #set up required Stan functions
  mod_circular_fun = stanvar(scode = "
    real mod_circular(real y) {
      return y - 2*pi()*floor((y + pi())/(2*pi()));
    }
  ",
                             block = 'functions')
  unwrap_von_mises = custom_family(
    "unwrap_von_mises", dpars = c("mu", "kappa"),
    links = c('identity',#identity link: the periodic likelihood wraps mu
              "softplus"), 
    lb = c(NA, 0), ub = c(NA, NA),
    type = "real",
  )
  
  stan_unwrap_fun = stanvar(scode = "
    real unwrap_von_mises_lpdf(real y, real mu, real kappa) {
      return von_mises_lpdf(y | mu, kappa);
    }
    real unwrap_von_mises_rng(real mu, real kappa) {
      return von_mises_rng(mu, kappa);
    }
  ",
                            block = 'functions') 
  
  bmod = brm(formula = formula,
             data = data,
             family = unwrap_von_mises,
             stanvars = stan_unwrap_fun + mod_circular_fun,
             prior = prior,
             ...
  )
  all_draws = as_draws_df(bmod)
  # mu_draws = as_draws_df(bmod, 
  #                        variable = 'Intercept',
  #                        dpar = 'mu')
  pbs =  c(0,0.5,1)+
    c(1,0,-1)*
    (1-interval)*0.5
  mu_q = with(all_draws,
              {
                quantile.circular(x = circular(Intercept,
                                               template = 'none'),
                                  probs = pbs)
              }
  )
  if(predictors)
  {
    mux_q = with(all_draws,
                 {
                   quantile.circular(x = circular(Intercept+b_x,
                                                  template = 'none'),
                                     probs = pbs)
                 }
    )
  }
  
  # kappa_draws = as_draws_df(bmod, 
  #                           variable = 'kappa',
  #                           regex = TRUE)
  if(est_kappa)
  {
    if(predictors)
    {
      kappa_q = with(all_draws,
                     {
                       softplus(x = quantile(x = Intercept_kappa,
                                             probs = pbs)
                       )
                     }
      )
      kappax_q = with(all_draws,
                      {
                        quantile(x = softplus(Intercept_kappa + b_kappa_x),
                                 probs = pbs)
                      }
      )
    }else{
      kappa_q = with(all_draws,
                     {
                       softplus(x = quantile(x = kappa,
                                             probs = pbs)
                       )
                     }
      )
    }
  }
  
  if(predictors)
  {
    rlst = list(mu = mu_q,
                mu_x = mux_q)
    rlst$kappa = if(est_kappa){kappa_q}else{NULL}
    rlst$kappa_x = if(est_kappa){kappax_q}else{NULL}
    rlst$model = if(return_model){bmod}else{NULL}
  }else{
    rlst = list(mu = mu_q)
    rlst$kappa = if(est_kappa){kappa_q}else{NULL}
    rlst$model = if(return_model){bmod}else{NULL}
  }
  return(rlst)
}

# Rhat_unwrap for every variable matching `variable`. The draws keep their
# chains (a draws_df column is one long chain, which hides exactly the
# between-chain disagreement R-hat is meant to catch).
#' Circular R-hat for every matching variable of a fit
#'
#' Applies [Rhat_unwrap()] to each variable matching `variable`, keeping
#' the chains.
#'
#' @param uwmod A brms fit or anything [posterior::as_draws_array()]
#'   accepts.
#' @param method `"mean"` or `"median"`, as in [Rhat_unwrap()].
#' @param variable,regex Variable selection passed to
#'   [posterior::subset_draws()].
#' @param digits Rounding.
#' @param ... Passed to [posterior::as_draws_array()].
#' @return A named numeric vector of R-hat values.
#' @export
UnwrapRhats = function(uwmod,
                       method = 'mean', # or median
                       variable = '^b_betai',
                       regex = TRUE,
                       digits = 5,
                       ...)
{
  draws = posterior::subset_draws(posterior::as_draws_array(uwmod, ...),
                                  variable = variable,
                                  regex = regex)
  rh = vapply(X = posterior::variables(draws),
              FUN = function(v) Rhat_unwrap(posterior::extract_variable_matrix(draws, v),
                                            method = method),
              FUN.VALUE = numeric(1))
  return( round(rh, digits = digits) )
}

#copy of log_lik_von_mises, with helper functions included & removal of circular formatting
#' Pointwise log-likelihood of the unwrap von Mises family
#'
#' brms calls this for [unwrap_von_mises] fits, so `loo(fit)` and
#' `log_lik(fit)` work. Censoring, truncation and weights are handled as
#' for brms's own von Mises family. You do not call it yourself.
#'
#' @param i Observation index.
#' @param prep A `brmsprep` object.
#' @return Log-likelihood draws for observation `i`.
#' @export
log_lik_unwrap_von_mises <- function(i, prep) {
  #remove circular formatting?
  prep$data$Y = as.numeric(prep$data$Y)
  
  args <- list(
    mu = get_dpar(prep, "mu", i),
    kappa = get_dpar(prep, "kappa", i = i)
  )
  
  # ----------- log_lik helper-functions -----------
  # compute (possibly censored) log_lik values
  # @param dist name of a distribution for which the functions
  #   d<dist> (pdf) and p<dist> (cdf) are available
  # @param args additional arguments passed to pdf and cdf
  # @param prep a brmsprep object
  # @return vector of log_lik values
  log_lik_censor <- function(dist, args, i, prep) {
    pdf <- get(paste0("d", dist), mode = "function")
    cdf <- get(paste0("p", dist), mode = "function")
    y <- prep$data$Y[i]
    cens <- prep$data$cens[i]
    if (is.null(cens) || cens == 0) {
      x <- do_call(pdf, c(y, args, log = TRUE))
    } else if (cens == 1) {
      x <- do_call(cdf, c(y, args, lower.tail = FALSE, log.p = TRUE))
    } else if (cens == -1) {
      x <- do_call(cdf, c(y, args, log.p = TRUE))
    } else if (cens == 2) {
      rcens <- prep$data$rcens[i]
      x <- log(do_call(cdf, c(rcens, args)) - do_call(cdf, c(y, args)))
    }
    x
  }
  
  # adjust log_lik in truncated models
  # @param x vector of log_lik values
  # @param cdf a cumulative distribution function
  # @param args arguments passed to cdf
  # @param i observation number
  # @param prep a brmsprep object
  # @return vector of log_lik values
  log_lik_truncate <- function(x, cdf, args, i, prep) {
    lb <- prep$data[["lb"]][i]
    ub <- prep$data[["ub"]][i]
    if (is.null(lb) && is.null(ub)) {
      return(x)
    }
    if (!is.null(lb)) {
      log_cdf_lb <- do_call(cdf, c(lb, args, log.p = TRUE))
    } else {
      log_cdf_lb <- rep(-Inf, length(x))
    }
    if (!is.null(ub)) {
      log_cdf_ub <- do_call(cdf, c(ub, args, log.p = TRUE))
    } else {
      log_cdf_ub <- rep(0, length(x))
    }
    # log(exp(x) - exp(y)), as brms's internal log_diff_exp
    log_diff_exp <- function(x, y) {
      ifelse(x > y, x + log(-expm1(y - x)), NaN)
    }
    x - log_diff_exp(log_cdf_ub, log_cdf_lb)
  }
  
  # weight log_lik values according to defined weights
  # @param x vector of log_lik values
  # @param i observation number
  # @param prep a brmsprep object
  # @return vector of log_lik values
  log_lik_weight <- function(x, i, prep) {
    weight <- prep$data$weights[i]
    if (!is.null(weight)) {
      x <- x * weight
    }
    x
  }
  
  
  out <- log_lik_censor(
    dist = "von_mises", args = args, i = i, prep = prep
  )
  out <- log_lik_truncate(
    out, cdf = pvon_mises, args = args, i = i, prep = prep
  )
  log_lik_weight(out, i = i, prep = prep)
}

#' Posterior predictions of the unwrap von Mises family
#'
#' brms calls these for [unwrap_von_mises] fits, so
#' `posterior_predict(fit)`, `predict(fit)`, `pp_check(fit)`,
#' `posterior_epred(fit)` and `fitted(fit)` work. You do not call them
#' yourself.
#'
#' `posterior_predict_unwrap_von_mises()` draws one heading per posterior
#' draw from a von Mises distribution with that draw's `mu` and `kappa`,
#' wrapped to `[-pi, pi)`, as brms does for its own von Mises family and
#' as Bambi's `predict(kind = "response")` does in Python. With truncation
#' bounds (`y | trunc(lb, ub)`), each draw is the first of `ntrys`
#' candidates that falls within the bounds; a draw with none in bounds is
#' `NA`, with a warning.
#'
#' `posterior_epred_unwrap_von_mises()` returns the mean direction `mu`
#' wrapped to `[-pi, pi)` with [wrap()]. Summarise these draws on the
#' circle ([circ_mean()], `interval_row(x, angular = TRUE)`), not with a
#' linear mean: `fitted(fit)` and `predict(fit)` average them linearly, so
#' their `Estimate` columns are not circular means.
#'
#' @param i Observation index.
#' @param prep A `brmsprep` object.
#' @param ntrys Candidates per draw for truncated models.
#' @param ... Unused.
#' @return Draws for observation `i` (`posterior_predict`), or a draws by
#'   observations matrix (`posterior_epred`), in radians.
#' @seealso [log_lik_unwrap_von_mises()], [simulate_angles()]
#' @export
posterior_predict_unwrap_von_mises <- function(i, prep, ntrys = 5, ...) {
  mu <- brms::get_dpar(prep, "mu", i = i)
  kappa <- brms::get_dpar(prep, "kappa", i = i)
  n <- prep$ndraws
  lb <- prep$data[["lb"]][i]
  ub <- prep$data[["ub"]][i]
  if (is.null(lb) && is.null(ub)) {
    return(wrap(brms::rvon_mises(n, mu = mu, kappa = kappa)))
  }
  if (is.null(lb)) lb <- -Inf
  if (is.null(ub)) ub <- Inf
  # brms has no von Mises quantile function, so sample by rejection, as
  # brms does for distributions without one. Column t holds try t.
  draws <- matrix(wrap(brms::rvon_mises(n * ntrys, mu = rep(mu, ntrys),
                                        kappa = rep(kappa, ntrys))),
                  nrow = n)
  inside <- draws >= lb & draws <= ub
  first <- max.col(inside, ties.method = "first")
  out <- draws[cbind(seq_len(n), first)]
  none <- !inside[cbind(seq_len(n), first)]
  if (any(none)) {
    warning(sum(none), " posterior predictive draw(s) for observation ", i,
            " had no candidate within the truncation bounds and are NA. ",
            "Increase 'ntrys'.", call. = FALSE)
    out[none] <- NA_real_
  }
  out
}

#' @rdname posterior_predict_unwrap_von_mises
#' @export
posterior_epred_unwrap_von_mises <- function(prep) {
  wrap(prep$dpars$mu)
}
