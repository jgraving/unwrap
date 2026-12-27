# Circular plots in base R and simulated intervals of mean directions.
#
# Part of the unwrap R package (library(unwrap)). The file can also be
# source()d after library(circular) and library(brms), as the example
# notebooks do.

# Set up functions --------------------------------------------------------
#function for estimating sd from kappa
#' Circular standard deviation of a von Mises distribution
#'
#' Mardia's circular standard deviation, `sqrt(-2 * log(R))`, where `R` is the mean resultant
#' length of the distribution.
#'
#' @param k Concentration.
#' @param method `"analytical"`, or `"simulation"` to estimate it from `n` simulated angles.
#' @param n Number of angles for `method = "simulation"`.
#' @return The standard deviation in radians.
#' @seealso [circular_sd()] for a sample of angles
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
#' Standard deviation of simulated von Mises angles as ordinary numbers
#'
#' Simulates angles around `pi`, the middle of `[0, 2 * pi)`, and computes their ordinary standard
#' deviation. For a small concentration it differs from the circular one, [MardiaSD()].
#'
#' @param k Concentration.
#' @param n Number of simulated angles.
#' @return The standard deviation in radians.
#' @seealso [MardiaSD()]
#' @examples
#' set.seed(1)
#' NormalSD(2)
#' MardiaSD(2)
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
#' @return The same directions in degrees, above -180 and at most 180.
#' @seealso [wrap_pi()] for radians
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
#' Move angles next to their circular mean, in degrees
#'
#' [unwrap_circular()] with the result in degrees.
#'
#' @param x Angles in radians.
#' @return Angles in degrees, each within 180 of the circular mean of all of them.
#' @seealso [unwrap_circular()]
#' @examples
#' unwrap_circular_deg(c(3.1, -3.1))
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
#' @param n Size of the sample.
#' @param mu Mean direction, in the unit `au`.
#' @param kappa Concentration.
#' @param au Unit of the angles, `"degrees"` or `"radians"`.
#' @param ar Rotation, `"clock"` or `"counter"`.
#' @return The circular mean of the sample, as a `circular` object.
#' @seealso [CI_vM()]
#' @examples
#' set.seed(1)
#' MeanRvm(n = 20, mu = 90, kappa = 2)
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
#' Simulated interval for the mean direction of a sample
#'
#' Simulates many von Mises samples of the size of `angles` and gives the quantiles of their
#' circular means. With `m2` and `k2`, the samples come from two von Mises distributions.
#'
#' @param angles The observed angles. Only their number is used.
#' @param m1,k1 Mean direction, in the unit `au`, and concentration.
#' @param m2,k2 Mean direction and concentration of the second distribution. `NA` for none.
#' @param w1 Share of the sample that comes from the first distribution.
#' @param force_mu Center the quantiles on the true mean direction.
#' @param n Number of simulated samples.
#' @param au,ar Unit of the angles and rotation, as in [MeanRvm()].
#' @param calc_q With `FALSE`, return the simulated means instead of their quantiles.
#' @param alternative `"one.sided"` or `"two.sided"`.
#' @param interval Probability mass of the interval.
#' @param speedup_parallel Simulate in parallel, on all cores but one.
#' @return The lower, middle and upper quantile, or for two distributions a list of them, `m1` and
#'   `m2`.
#' @seealso [PlotCI_vM()] to draw it
#' @examples
#' set.seed(1)
#' CI_vM(angles = 1:20, m1 = 45, k1 = 2, n = 500, speedup_parallel = FALSE)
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


#' Draw an interval of directions as an arc
#'
#' Adds the arc to a plot of the circular package with zero at the top and clockwise angles.
#'
#' @param ci_vec Lower, middle and upper angle in degrees, from [CI_vM()], or six angles for two
#'   distributions.
#' @param col,lwd Color and width of the line.
#' @param radius Radius of the arc.
#' @param ... Other arguments of [graphics::lines()].
#' @return Nothing. It draws on the current plot.
#' @seealso [CI_vM()], [PCfun()]
#' @examples
#' PCfun(c(10, 25, 40, 55, 80))
#' PlotCI_vM(c(20, 42, 64))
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


#' Simulate a von Mises sample and plot it with its summaries
#'
#' Draws the sample on a circle with its density, its mean vector, its circular standard deviation
#' and, if you ask for it, a simulated interval for the mean direction.
#'
#' @param k Concentration.
#' @param m Mean direction in degrees.
#' @param ndata Size of the sample.
#' @param lw Width of the lines.
#' @param calc_ci Add a simulated interval for the mean direction ([CI_vM()]).
#' @param pcol,mvcol,sdcol,cicol,denscol Colors of the points, the mean vector, the standard
#'   deviation, the interval and the density. The defaults are the variables `col_obs`, `col_rho`,
#'   `col_sd` and `col_pdf` of the calling session.
#' @param bins,stack,sep,shrink Arguments of [circular::plot.circular()].
#' @param refline A reference direction in degrees. `NA` for none.
#' @param save_sample Return the simulated sample.
#' @param seed Seed of the random numbers.
#' @param titleline Line of the margin for the title.
#' @param ... Other arguments of [circular::points.circular()].
#' @return The simulated sample if `save_sample = TRUE`, otherwise nothing.
#' @seealso [PCfun()] for observed angles
#' @examples
#' DescriptCplot(k = 3, m = 45, pcol = "gray30", mvcol = "darkblue", sdcol = "orange",
#'               denscol = "gray60")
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
#' Zero is at the top, and angles increase clockwise.
#'
#' @param angles Angles in degrees.
#' @param col Color of the points.
#' @param shrink Size of the plot, as in [circular::plot.circular()]. Larger values make the circle
#'   smaller.
#' @param title Text of the title.
#' @param plot_rho Draw the mean vector.
#' @param side Margin of the title: 1 for the bottom, 3 for the top.
#' @param ... Other arguments of [circular::plot.circular()].
#' @return Nothing. It draws a plot.
#' @seealso [PlotCI_vM()] to add an interval
#' @examples
#' PCfun(c(10, 25, 40, 55, 80), title = "Headings")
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
#' Histogram with the values on the vertical axis
#'
#' @param data A numeric vector.
#' @param breaks Bins, as in [graphics::hist()].
#' @param ylab,xlab,ylim,main,axes Labels, limits and axes, as in [graphics::plot()].
#' @param col,border Fill and border of the bars.
#' @param ... Other arguments of [graphics::rect()].
#' @return Nothing. It draws a plot.
#' @examples
#' VertHist(c(1, 2, 2, 3, 3, 3, 4), breaks = 4, ylab = "value")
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
#' Contours of the density of posterior mean vectors
#'
#' Adds the density of points in the unit circle, one per posterior draw, to a plot. The direction
#' of a point is the mean direction, and its distance from the center the mean resultant length.
#'
#' @param draws A data frame of posterior draws.
#' @param palette,alpha Name of the palette and opacity, as in [grDevices::hcl.colors()].
#' @param nlevels Number of contour levels.
#' @param x_string,y_string R expressions for the coordinates, evaluated in `draws`.
#' @param ngrid Size of the grid of [MASS::kde2d()].
#' @param cropc Leave out the density outside the unit circle.
#' @param denstype Levels of the contours: `"relative"` or `"normalised"`.
#' @return Nothing. It draws on the current plot.
#' @examplesIf requireNamespace("MASS", quietly = TRUE)
#' set.seed(1)
#' draws <- data.frame(Intercept = rnorm(500, 0.5, 0.2), Intercept_kappa = rnorm(500, 2, 0.3))
#' plot(NULL, xlim = c(-1, 1), ylim = c(-1, 1), asp = 1, xlab = "", ylab = "")
#' Draws2Cont(draws, x_string = "sin(Intercept) * circular::A1(softplus(Intercept_kappa))",
#'            y_string = "cos(Intercept) * circular::A1(softplus(Intercept_kappa))")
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


#TODO replace and archive
# Rhat_unwrap for every variable matching `variable`. The draws keep their
# chains (a draws_df column is one long chain, which hides exactly the
# between-chain disagreement R-hat is meant to catch).
#' R-hat of several angles of a fit
#'
#' [Rhat_unwrap()] of every variable whose name matches `variable`.
#'
#' @param uwmod A brms fit, or any object that [posterior::as_draws_array()] reads.
#' @param method Center of the deviations, as in [Rhat_unwrap()].
#' @param variable Names of the variables, or a regular expression.
#' @param regex Whether `variable` is a regular expression.
#' @param digits Number of digits to round to.
#' @param ... Other arguments of [posterior::as_draws_array()].
#' @return A named vector of R-hat values.
#' @seealso [diagnose_fit()] for the complete table
#' @examples
#' set.seed(1)
#' draws <- array(rnorm(2000, pi, 0.1), dim = c(500, 2, 2),
#'                dimnames = list(NULL, NULL, c("b_betai1", "b_betai2")))
#' UnwrapRhats(draws)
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
