
# specialized methods for the human garki model

# The garki module for the XH component ----

#' @title The `garki` module for the **XH** component
#'
#' @description
#' In 1974, a mathematical model was developed as part of The Garki Project.
#' This implements a slightly modified version of the Garki model for
#' malaria infection dynamics \insertRef{DietzK1974GarkiModel}{ramp.library}
#' The model tracks multiple stages of infection and immunity, originally
#' designed to capture the dynamics of *P. falciparum* malaria in the Garki
#' district of Nigeria.
#'
#' @section State Variables:
#'
#' \describe{
#'   \item{`H`}{total human (or host) population density}
#'   \item{\eqn{x_2} or `x2`}{density of newly infected humans}
#'   \item{\eqn{y_1} or `y1`}{density of individuals with patent infections (stage 1)}
#'   \item{\eqn{y_2} or `y2`}{density of individuals with patent infections (stage 2)}
#'   \item{\eqn{y_3} or `y3`}{density of individuals with patent infections (stage 3, semi-immune)}
#'   \item{\eqn{x_3} or `x3`}{density of non-immune individuals who cleared infection}
#'   \item{\eqn{x_4} or `x4`}{density of semi-immune susceptibles}
#'   \item{\eqn{x_1} or `x1 = H-x2-y1-y3-x3-x4`}{density of susceptible non-immune humans}
#' }
#'
#' @section Dynamical Term:
#'
#' \describe{
#'   \item{\eqn{h} or `foi`}{The force of infection}
#'   \item{\eqn{\eta} or `ar`}{The attack rate}
#' }
#'
#' + The system of differential equations uses the FoI \eqn{h}
#' + The discrete time system uses the AR \eqn{\eta}.
#'
#' @inheritSection ramp.xds::SIS Demography
#'
#' @section Parameters:
#' \describe{
#'   \item{\eqn{r_1} or `r1`}{recovery rate for simple infections of non-immune individuals}
#'   \item{\eqn{r_2} or `r2`}{recovery rate or simple infections of semi-immune individuals}
#'   \item{\eqn{\alpha_1} or `alpha1`}{progression rate from \eqn{y_1} to \eqn{y_2}}
#'   \item{\eqn{\alpha_2} or `alpha2`}{progression rate from \eqn{y_2} to \eqn{y_3}}
#'   \item{\eqn{\nu} or `nu`}{rate of progression from newly infected to patent infection}
#'   \item{`b`}{transmission probability from mosquito to human}
#'   \item{\eqn{c_1} or `c1`}{transmission probability from human to mosquito for \eqn{y_1}}
#'   \item{\eqn{c_2} or `c2`}{transmission probability from human to mosquito for \eqn{y_2}}
#'   \item{\eqn{c_3} or `c3`}{transmission probability from human to mosquito for \eqn{y_3}}
#'   \item{\eqn{q_1} or `q1`}{test positivity for \eqn{y_1}}
#'   \item{\eqn{q_2} or `q2`}{test positivity for \eqn{y_2}}
#'   \item{\eqn{q_3} or `q3`}{test positivity for \eqn{y_3}}
#' }
#'
#' @section Prevalence:
#' True prevalence is \deqn{x = \frac{\textstyle{y_1+y_2+y_3}}{\textstyle H}}
#' Observed prevalence is \deqn{x_q = \frac{\textstyle{q_1 y_1+q_2 y_2+q_3 y_3}}{\textstyle H}}
#'
#'
#' @section Clearing Infections:
#'
#' \deqn{R_i =\frac{\textstyle{h}}{\textstyle{e^{h/r_i}-1}}}
#' for \eqn{i = 1,2}
#'
#' @section DTS:
#'
#' \deqn{\begin{array}{rl}
#' \Delta H &= \mathbf{B}(t,y)-\mathbf{D}(t,H) \\
#' \Delta x_2 &= hx_1-\nu x_2-\mathbf{D}(t,x_2) \\
#' \Delta x_3 &= R_2y_3-hx_3-\mathbf{D}(t,x_3) \\
#' \Delta x_4 &= hx_3-\nu x_4-\mathbf{D}(t,x_4) \\
#' \Delta y_1 &= \nu x_2-\alpha_1y_1-\mathbf{D}(t,y_1) \\
#' \Delta y_2 &= \alpha_1y_1-R_1y_2-\alpha_2y_2-\mathbf{D}(t,y_2) \\
#' \Delta y_3 &= \alpha_2y_2+\nu x_4-R_2y_3-\mathbf{D}(t,y_3)
#' \end{array}}
#'
#' @section ODE:
#'
#' \deqn{\begin{array}{rl}
#' dH/dt &= \mathbf{B}(t,y)-\mathbf{D}(t,H) \\
#' dx_2/dt &= hx_1-\nu x_2-\mathbf{D}(t,x_2) \\
#' dx_3/dt &= R_2y_3-hx_3-\mathbf{D}(t,x_3) \\
#' dx_4/dt &= hx_3-\nu x_4-\mathbf{D}(t,x_4) \\
#' dy_1/dt &= \nu x_2-\alpha_1y_1-\mathbf{D}(t,y_1) \\
#' dy_2/dt &= \alpha_1y_1-R_1y_2-\alpha_2y_2-\mathbf{D}(t,y_2) \\
#' dy_3/dt &= \alpha_2y_2+\nu x_4-R_2y_3-\mathbf{D}(t,y_3)
#' \end{array}}
#'
#'
#'
#' @references
#' \insertRef{DietzK1974GarkiModel}{ramp.library}
#'
#' @seealso
#' + [ramp.xds::XH_module_list]
#' + [dXHdt.garki] and [Update_XHt.garki]
#' @name garki
#' @rdname garki
NULL


#' @title Compute the derivatives for `garki` (**XH**)
#' @importFrom Rdpack reprompt
#' @description Implements a continuous time version of the Garki model.
#' The derivatives for the `garki` module are:
#' \deqn{\begin{array}{rl}
#' dH/dt &= \mathbf{B}(t,y)-\mathbf{D}(t,H) \\
#' dx_2/dt &= hx_1-\nu x_2-\mathbf{D}(t,x_2) \\
#' dy_1/dt &= \nu x_2-\alpha_1y_1-\mathbf{D}(t,y_1) \\
#' dy_2/dt &= \alpha_1y_1-R_1y_2-\alpha_2y_2-\mathbf{D}(t,y_2) \\
#' dy_3/dt &= \alpha_2y_2+\nu x_4-R_2y_3-\mathbf{D}(t,y_3) \\
#' dx_3/dt &= R_2y_3-hx_3-\mathbf{D}(t,x_3) \\
#' dx_4/dt &= hx_3-\nu x_4-\mathbf{D}(t,x_4)
#' \end{array}}
#' Here \eqn{h} is `foi`, \eqn{R_1=h/(\exp(h/r_1)-1)}, and
#' \eqn{R_2=h/(\exp(h/r_2)-1)}.
#' The term \eqn{\mathbf{B}(t,y)} is returned by [ramp.xds::Births], and
#' \eqn{\mathbf{D}(t,X)} is returned by [ramp.xds::Deaths] for population \eqn{X}.
#' @inheritParams ramp.xds::dXHdt
#' @return a [numeric] vector
#' @references{This implements a version of the model
#' developed for the Garki Project
#' \insertRef{DietzK1974GarkiModel}{ramp.library}}
#' @keywords internal
#' @export
dXHdt.garki = function(t, y, xds_obj, i){

  foi <- xds_obj$terms$FoI[[i]]

  with(get_XH_vars(y, xds_obj, i),{
    with(xds_obj$XH_obj[[i]],{
      R1 = foi/(exp(foi/r1) - 1)
      R2 = foi/(exp(foi/r2) - 1)

      dH = Births(t, y, xds_obj, i) - Deaths(t, H, xds_obj, i)
      dx2 = foi*x1 - nu*x2 - Deaths(t, x2, xds_obj, i)
      dy1 = nu*x2 - alpha1*y1  - Deaths(t, y1, xds_obj, i)
      dy2 = alpha1*y1 - R1*y2 - alpha2*y2 - Deaths(t, y2, xds_obj, i)
      dy3 = alpha2*y2 + nu*x4 - R2*y3 - Deaths(t, y3, xds_obj, i)
      dx3 = R2*y3 - foi*x3 - Deaths(t, x3, xds_obj, i)
      dx4 = foi*x3 - nu*x4 - Deaths(t, x4, xds_obj, i)
      return(c(dH, dx2, dy1, dy2, dy3, dx3, dx4))
    })
  })
}

#' @title Compute the derivatives for `garki` (**XH**)
#' @importFrom Rdpack reprompt
#' @description Implements a continuous time version of the Garki model.
#' The derivatives for the `garki` module are:
#' \deqn{\begin{array}{rl}
#' \Delta H &= \mathbf{B}(t,y) - \mathbf{D}(t,H) \\
#' \Delta x_2 &= hx_1-\nu x_2-\mathbf{D}(t,x_2) \\
#' \Delta y_1 &= \nu x_2-\alpha_1y_1-\mathbf{D}(t,y_1) \\
#' \Delta y_2 &= \alpha_1y_1-R_1y_2-\alpha_2y_2-\mathbf{D}(t,y_2) \\
#' \Delta y_3 &= \alpha_2y_2+\nu x_4-R_2y_3-\mathbf{D}(t,y_3) \\
#' \Delta x_3 &= R_2y_3-hx_3-\mathbf{D}(t,x_3) \\
#' \Delta x_4 &= hx_3-\nu x_4-\mathbf{D}(t,x_4)
#' \end{array}}
#' Here \eqn{\eta} is `ar`, \eqn{R_1=\eta/(\exp(\eta/r_1)-1)}, and
#' \eqn{R_2=\eta/(\exp(\eta/r_2)-1)}.
#' The term \eqn{\mathbf{B}(t,y)} is returned by [ramp.xds::Births], and
#' \eqn{\mathbf{D}(t,X)} is returned by [ramp.xds::Deaths] for population \eqn{X}.
#' @inheritParams ramp.xds::dXHdt
#' @return a [numeric] vector
#' @references{This implements a version of the model
#' developed for the Garki Project
#' \insertRef{DietzK1974GarkiModel}{ramp.library}}
#' @keywords internal
#' @export
Update_XHt.garki = function(t, y, xds_obj, i){

  ar <- xds_obj$terms$AR[[i]]

  with(get_XH_vars(y, xds_obj, i),{
    with(xds_obj$XH_obj[[i]],{
      R1 = ar/(exp(ar/r1) - 1)
      R2 = ar/(exp(ar/r2) - 1)

      Ht <- H + Births(t, y, xds_obj, i) - Deaths(t, H, xds_obj, i)

      x2t = x2 + ar*x1 - nu*x2 - Deaths(t, x2, xds_obj, i)
      y1t = y1 + nu*x2 - alpha1*y1  - Deaths(t, y1, xds_obj, i)
      y2t = y2 + alpha1*y1 - R1*y2 - alpha2*y2 - Deaths(t, y2, xds_obj, i)
      y3t = y3 + alpha2*y2 + nu*x4 - R2*y3 - Deaths(t, y3, xds_obj, i)
      x3t = x3 + R2*y3 - ar*x3 - Deaths(t, x3, xds_obj, i)
      x4t = x4 + ar*x3 - nu*x4 - Deaths(t, x4, xds_obj, i)

      return(c(Ht, x2t, y1t, y2t, y3t, x3t, x4t))
    })
  })
}

#' @title Get the state variables for `garki` (**XH**)
#' @description Extract the state variables for the `garki` module
#' from `y` and return them by name in a list for use during model solving.
#' Also compute `x1 = H - x2 - x3 - x4 - y1 - y2 - y3`.
#' @inheritParams ramp.xds::get_XH_vars
#' @return a named [list] of state variables and module-specific derived quantities
#' @keywords internal
#' @export
#' @note Variable indices are stored at `xds_obj$XH_obj[[i]]$ix`.
get_XH_vars.garki <- function(y, xds_obj, i) {
  with(xds_obj$XH_obj[[i]]$ix,{
    H <- y[H_ix]
    x2 <- y[x2_ix]
    x3 <- y[x3_ix]
    x4 <- y[x4_ix]
    y1 <- y[y1_ix]
    y2 <- y[y2_ix]
    y3 <- y[y3_ix]
    x1 <- H - x2 - x3 - x4 - y1 - y2 - y3
    return(list(H=H,x1=x1,x2=x2,x3=x3,x4=x4,y1=y1,y2=y2,y3=y3))})
}


#' @title Size of effective infectious human population
#' @description Implements [F_I] for the garki model.
#' @inheritParams ramp.xds::F_I
#' @return a [numeric] vector of length `nStrata`
#' @keywords internal
#' @export
F_I.garki <- function(t, y, xds_obj, i){
  with(get_XH_vars(y, xds_obj,i),
    c1*y1 + c2*y2 + c3*y3
)}

#' @title Size of effective infectious human population
#' @description Implements [F_H] for the SIS model.
#' @inheritParams ramp.xds::F_H
#' @return a [numeric] vector of length `nStrata`
#' @keywords internal
#' @export
F_H.garki <- function(t, y, xds_obj, i){
  with(get_XH_vars(y, xds_obj,i),{
    return(H)
  })
}

#' @title Infection blocking pre-erythrocytic immunity
#' @description Implements [F_infectivity] for the garki model.
#' @inheritParams ramp.xds::F_infectivity
#' @return a [numeric] vector of length `nStrata`
#' @keywords internal
#' @export
F_infectivity.garki <- function(y, xds_obj, i) {
  with(xds_obj$XH_obj[[i]], b)
}

#' @title Make a module object for `garki` (**XH**)
#' @description Create a `garki` module object and initialize its parameters.
#' Inspect parameters with [get_XH_pars.garki] and change supported values
#' with [change_XH_pars.garki]. Values in `options` override parameter arguments.
#' @seealso [get_XH_pars.garki], [change_XH_pars.garki]
#' @param nStrata is the number of population strata
#' @param options an [list]
#' @param b transmission probability (efficiency) from mosquito to human
#' @param r1 a [numeric] recovery rate for non-immunes
#' @param r2 a [numeric]recovery rate for partially immunes
#' @param nu a [numeric]incubation period
#' @param alpha1 a [numeric] rate of losing infectivity
#' @param alpha2 a [numeric] rate of acquiring immunity
#' @param c1 infectiousness for y1
#' @param c2 infectiousness for y2
#' @param c3 infectiousness for y3
#' @param q1 test positivity for y1
#' @param q2 test positivity for y2
#' @param q3 test positivity for y3
#'
#' @return a [list]
#' @keywords internal
#' @param q test positivity; a numeric scalar or input of length `nStrata`
#' @export
make_XH_obj_garki = function(nStrata, options=list(), b=0.55,
                             r1=.0023, r2=.023, nu=1/15,
                             alpha1=.002, alpha2=.00019,
                             c1=1, c2=0, c3=0,
                             q1=1, q2=1, q3=0.7){
  with(options,{

    garki = list()
    class(garki) <- "garki"
    garki$b=checkIt(b, nStrata)
    garki$r1=checkIt(r1, nStrata)
    garki$r2=checkIt(r2, nStrata)
    garki$nu=checkIt(nu, nStrata)
    garki$alpha1=checkIt(alpha1, nStrata)
    garki$alpha2=checkIt(alpha2, nStrata)
    garki$c1=checkIt(c1, nStrata)
    garki$c2=checkIt(c2, nStrata)
    garki$c3=checkIt(c3, nStrata)
    garki$q1=checkIt(q1, nStrata)
    garki$q2=checkIt(q2, nStrata)
    garki$q3=checkIt(q3, nStrata)


    return(garki)
  })}


#' @title Set up the module object for `garki` (**XH**)
#' @description
#'
#' Set up a `garki` module object for the **XH** component and the \eqn{i^{th}} host species.
#'
#' + Set the module name to `garki`.
#' + Create the module object with [make_XH_obj_garki], passing `nStrata[i]` and `options`.
#' + Set initial values using [ramp.xds::setup_XH_inits], passing `options` to override defaults.
#' + Initialize the time-spent matrix using [ramp.xds::setup_timespent.setup].
#' + Initialize birth and death rates using [ramp.xds::setup_demog_obj].
#' + Initialize blood search weights using [ramp.xds::setup_blood_search_weights.setup].
#' + Initialize time away using [ramp.xds::setup_time_away.setup].
#' + Initialize travel EIR using [ramp.xds::setup_travel_eir.no_travel].
#' + Return the updated **`xds`** model object.
#'
#' @seealso [garki], [make_XH_obj_garki]
#'
#' @note The module object is stored at `xds_obj$XH_obj[[i]]`
#'
#' @inheritParams ramp.xds::setup_XH_obj
#' @return an **`xds`** model object
#' @keywords internal
#' @export
setup_XH_obj.garki = function(XHname, residence, xds_obj, options=list(), i=1){
  xds_obj$XHname = "garki"
  xds_obj$XH_obj[[i]] = make_XH_obj_garki(xds_obj$nStrata[i], options)
  xds_obj <- setup_XH_inits(xds_obj, options=options, i=i)
  xds_obj <- setup_timespent("setup", xds_obj, list(residence=residence), i)
  xds_obj <- setup_demog_obj(xds_obj, i)
  xds_obj <- setup_blood_search_weights("setup", xds_obj, i=i)
  xds_obj <- setup_time_away("setup", xds_obj, i=i)
  xds_obj <- setup_travel_eir("no_travel", xds_obj, i=i)
  return(xds_obj)
}


#' @title Get parameters for `garki` (**XH**)
#' @description Return the parameters for the `garki` module as a named list.
#' @inheritParams ramp.xds::get_XH_pars
#' @seealso [make_XH_obj_garki], [change_XH_pars.garki]
#' @return a named [list] of parameter values
#' @keywords internal
#' @export
get_XH_pars.garki <- function(xds_obj, i=1) {
  with(xds_obj$XH_obj[[i]], list(b=b, r1=r1,
    r2=r2, nu=nu, alpha1=alpha1, alpha2=alpha2,
    c1=c1, c2=c2, c3=c3, q1=q1, q2=q2, q3=q3
  ))
}

#' @title Change parameters for `garki` (**XH**)
#' @seealso [make_XH_obj_garki], [get_XH_pars.garki]
#' @description Change parameter values named in `options` for the `garki`
#' module, leaving other values unchanged.
#' @inheritParams ramp.xds::change_XH_pars
#' @return an **`xds`** model object
#' @keywords internal
#' @export
change_XH_pars.garki <- function(xds_obj, options=list(), i=1) {
  nHabitats <- xds_obj$nHabitats
  with(xds_obj$XH_obj[[i]], with(options,{
    xds_obj$XH_obj[[i]]$b <- b
    xds_obj$XH_obj[[i]]$r1 <- r1
    xds_obj$XH_obj[[i]]$r2 <- r2
    xds_obj$XH_obj[[i]]$nu <- nu
    xds_obj$XH_obj[[i]]$alpha1 <- alpha1
    xds_obj$XH_obj[[i]]$alpha2 <- alpha2
    xds_obj$XH_obj[[i]]$c1 <- c1
    xds_obj$XH_obj[[i]]$c2 <- c2
    xds_obj$XH_obj[[i]]$c3 <- c3
    xds_obj$XH_obj[[i]]$q1 <- q1
    xds_obj$XH_obj[[i]]$q2 <- q2
    xds_obj$XH_obj[[i]]$q3 <- q3

    return(xds_obj)
  }))}


#' @title Make initial values for `garki` (**XH**)
#' @description Create a named list of initial values for the `garki` module.
#' Values in `options` override the defaults.
#' @details Initial values must be numeric scalars or have length `nStrata`.
#' Scalars are expanded to that length. Require positive `H` in every stratum.
#' @note We use H instead of x, but other variables are passed in the same order as they are presented in the original paper.
#' @param nStrata is the number of population strata
#' @param options a [list] with values to override default values
#' @param H a [numeric] initial value for total human population density
#' @param x2 a [numeric] initial value for the variable x2
#' @param y1 a [numeric] initial value for the variable y1
#' @param y2 a [numeric] initial value for the variable y2
#' @param y3 a [numeric] initial value for the variable y3
#' @param x3 a [numeric] initial value for the variable x3
#' @param x4 a [numeric] initial value for the variable x4
#' @return a named [list] of initial values
#' @keywords internal
#' @export
#' @seealso [setup_XH_inits.garki], [change_XH_inits.garki]
make_XH_inits_garki <- function(nStrata, options = list(), H=1000, x2=0, y1=0, y2=0, y3=0, x3=0, x4=0) {
  with(options,{
    H = checkIt(H, nStrata)
    x2 = checkIt(x2, nStrata)
    y1 = checkIt(y1, nStrata)
    y2 = checkIt(y2, nStrata)
    y3 = checkIt(y3, nStrata)
    x3 = checkIt(x3, nStrata)
    x4 = checkIt(x4, nStrata)
    return(list(H=H,x2=x2,y1=y1,y2=y2,y3=y3,x3=x3,x4=x4))
})}

#' @title Set up initial values for `garki` (**XH**)
#' @description Set up initial values for the `garki` module using
#' [make_XH_inits_garki]. Values in `options` override the defaults.
#' @inheritParams ramp.xds::setup_XH_inits
#' @return an **`xds`** model object
#' @keywords internal
#' @export
#' @seealso [change_XH_inits.garki]
#' @note Initial values are stored at `xds_obj$XH_obj[[i]]$inits`.
#' @seealso [ramp.xds::get_XH_inits]
setup_XH_inits.garki = function(xds_obj, options=list(), i=1){
  xds_obj$XH_obj[[i]]$inits = with(xds_obj, make_XH_inits_garki(xds_obj$nStrata[i], options))
  return(xds_obj)
}

#' @title Change initial values for `garki` (**XH**)
#' @description Change initial values named in `options` for the `garki`
#' module, leaving other values unchanged.
#' @inheritParams ramp.xds::change_XH_inits
#' @return an **`xds`** model object
#' @keywords internal
#' @export
#' @seealso [make_XH_inits_garki], [setup_XH_inits.garki]
#' @note Stored initial values for this module are at
#' `xds_obj$XH_obj[[i]]$inits`.
change_XH_inits.garki = function(xds_obj, options=list(), i=1){
  with(xds_obj$XH_obj[[i]]$inits,
    with(options,{
      xds_obj$XH_obj[[i]]$inits$H = H
      xds_obj$XH_obj[[i]]$inits$x2 = x2
      xds_obj$XH_obj[[i]]$inits$y1 = y1
      xds_obj$XH_obj[[i]]$inits$y2 = y2
      xds_obj$XH_obj[[i]]$inits$y3 = y3
      xds_obj$XH_obj[[i]]$inits$x3 = x3
      xds_obj$XH_obj[[i]]$inits$x4 = x4
      return(xds_obj)
}))}


#' @title Set up variable indices for `garki` (**XH**)
#' @description Assign consecutive variable indices for the `garki` module,
#' starting after `xds_obj$max_ix`, and update the maximum index.
#' Allocate blocks in the order `H_ix`, `x2_ix`, `y1_ix`, `y2_ix`, `y3_ix`, `x3_ix`, `x4_ix`.
#' Each block has length `nStrata[i]`.
#' @inheritParams ramp.xds::setup_XH_ix
#' @return an **`xds`** model object
#' @importFrom utils tail
#' @keywords internal
#' @export
#' @note Indices are stored at `xds_obj$XH_obj[[i]]$ix`.
#' The maximum index is stored at `xds_obj$max_ix`.
setup_XH_ix.garki <- function(xds_obj, i) {with(xds_obj,{

  H_ix <- seq(from = max_ix+1, length.out=nStrata[i])
  max_ix <- tail(H_ix, 1)

  x2_ix <- seq(from = max_ix+1, length.out=nStrata[i])
  max_ix <- tail(x2_ix, 1)

  y1_ix <- seq(from = max_ix+1, length.out=nStrata[i])
  max_ix <- tail(y1_ix, 1)

  y2_ix <- seq(from = max_ix+1, length.out=nStrata[i])
  max_ix <- tail(y2_ix, 1)

  y3_ix <- seq(from = max_ix+1, length.out=nStrata[i])
  max_ix <- tail(y3_ix, 1)

  x3_ix <- seq(from = max_ix+1, length.out=nStrata[i])
  max_ix <- tail(x3_ix, 1)

  x4_ix <- seq(from = max_ix+1, length.out=nStrata[i])
  max_ix <- tail(x4_ix, 1)

  xds_obj$max_ix <- max_ix
  xds_obj$XH_obj[[i]]$ix = list(H_ix = H_ix,  x2_ix = x2_ix,
                        y1_ix = y1_ix,  y2_ix = y2_ix,  y3_ix = y3_ix,
                        x3_ix = x3_ix,  x4_ix = x4_ix)

  return(xds_obj)
})}


#' @title Parse outputs for `garki` (**XH**)
#' @description Extract the model state outputs for the `garki` module
#' from `outputs` and return them by name in a list.
#' Also compute `x1 = H-x2-x3-x4-y1-y2-y3`.
#' @note Variable indices are stored at `xds_obj$XH_obj[[i]]$ix`.
#' @inheritParams ramp.xds::parse_XH_orbits
#' @return a [list]
#' @keywords internal
#' @export
parse_XH_orbits.garki <- function(outputs, xds_obj, i) {
  with(xds_obj$XH_obj[[i]]$ix,{
    H = outputs[,H_ix]
    x2 = outputs[,x2_ix]
    y1 = outputs[,y1_ix]
    y2 = outputs[,y2_ix]
    y3 = outputs[,y3_ix]
    x3 = outputs[,x3_ix]
    x4 = outputs[,x4_ix]
    x1 <- H - x2 - x3 - x4 - y1 - y2 - y3
    return(list(H=H, x1=x1, x2=x2, y1=y1, y2=y2, y3=y3, x3=x3, x4=x4))
})}


#' @title Compute the "true" prevalence of infection / parasite rate
#' @description Compute the true pr for the garki model.
#' @inheritParams ramp.xds::F_prevalence
#' @return a [numeric] vector of length `nStrata`
#' @keywords internal
#' @export
F_prevalence.garki <- function(vars, XH_obj) {
  pr = with(XH_obj, with(vars, (y1+y2+y3)/H))
  return(pr)
}

#' @title Compute observed prevalence
#' @description Return observed prevalence for the `garki` module as
#' `q` times the true prevalence returned by [ramp.xds::F_prevalence].
#' @inheritParams ramp.xds::F_pr_obs
#' @return a [numeric] vector of length `nStrata`
#' @seealso [garki]
#' @keywords internal
#' @export
F_pr_obs.garki <- function(vars, XH_obj) {
  with(XH_obj, with(vars,
   (q1*y1+q2*y2+q3*y3)/H
))}

#' @title Infection blocking pre-erythrocytic immunity
#' @description Implements [F_ni] for the SIR model.
#' @inheritParams ramp.xds::F_ni
#' @return a [numeric] vector of length `nStrata`
#' @keywords internal
#' @export
F_ni.garki <- function(vars, XH_obj) {
  with(vars, with(XH_obj, (c1*y1+c2*y2+c3*y3)/H))
}


#' @title Compute the HTC for the garki model
#' @description Implements [get_HTC] for the garki model
#' @inheritParams ramp.xds::get_HTC
#' @return a [numeric] vector
#' @keywords internal
#' @export
get_HTC.garki <- function(xds_obj, i) {
  with(xds_obj$XH_obj[[i]],
       return(1/r1)
  )
}

#' @title Check `garki` (**XH**)
#'
#' @inheritParams ramp.xds::check_XH
#'
#' @return an **`xds`** model object
#' @keywords internal
#' @export
check_XH.garki = function(xds_obj, t=0, i){
  return(xds_obj)
}

#' @title Get the skill set for `garki` (**XH**)
#'
#' @description Return the capabilities and compatibilities of the `garki` module as a list.
#'
#' @inheritParams ramp.xds::get_skillset_XH
#'
#' @return the **XH** module skill set, as a list
#' @keywords internal
#'
#' @export
get_skillset_XH.garki = function(xds_obj,i){
  skills =   list(
    dts         = TRUE,
    xde         = TRUE,
    delay       = FALSE,
    demography  = TRUE,
    malaria     = TRUE,
    pr_obs      = TRUE,
    pf_lm       = FALSE,
    pf_rdt      = FALSE,
    pf_pcr      = FALSE,
    mda         = TRUE,
    msat        = TRUE
  )
  return(skills)
}


#' Plot the density of infected individuals for the garki model
#'
#' @inheritParams ramp.xds::xds_plot_X
#' @keywords internal
#' @export
xds_plot_X.garki = function(xds_obj, i=1, clrs=viridisLite::turbo(7), llty=1, add=FALSE){
  XH = xds_obj$outputs$orbits$XH[[i]]
  times = xds_obj$outputs$time

  if(add==FALSE)
    with(XH,
         plot(times, 0*times, type = "n", ylim = c(0, max(H)),
              ylab = "# Infected", xlab = "times"))

  xds_lines_X_garki(times, XH, xds_obj, clrs, llty)
}

#' Add lines for the density of infected individuals for the garki model
#'
#' @param times time points for the observations
#' @param XH a list with the outputs of parse_outputs_X_SIS
#' @param xds_obj an **`xds`** model object
#' @param clrs a vector of colors
#' @param llty an integer (or integers) to set the `lty` for plotting
#'
#' @keywords internal
#' @export
xds_lines_X_garki= function(times, XH, xds_obj, clrs=viridisLite::turbo(8), llty=1){
  with(XH,{
    if(xds_obj$nStrata==1){
      lines(times, x1, col=clrs[1], lty = llty[1])
      lines(times, x2, col=clrs[2], lty = llty[1])
      lines(times, y1, col=clrs[3], lty = llty[1])
      lines(times, y2, col=clrs[4], lty = llty[1])
      lines(times, y3, col=clrs[5], lty = llty[1])
      lines(times, x3, col=clrs[6], lty = llty[1])
      lines(times, x4, col=clrs[7], lty = llty[1])
      lines(times, H, col=clrs[8], lty = llty[1])
    }
    if(xds_obj$nStrata>1){
      if (length(clrs)==1) clrs=rep(clrs, xds_obj$nStrata)
      if (length(llty)==1) llty=rep(llty, xds_obj$nStrata)
      for(i in 1:xds_obj$nStrata){
        lines(times, x1[,i], col=clrs[1], lty = llty[i])
        lines(times, x2[,i], col=clrs[2], lty = llty[i])
        lines(times, y1[,i], col=clrs[3], lty = llty[i])
        lines(times, y2[,i], col=clrs[4], lty = llty[i])
        lines(times, y3[,i], col=clrs[5], lty = llty[i])
        lines(times, x3[,i], col=clrs[6], lty = llty[i])
        lines(times, x4[,i], col=clrs[7], lty = llty[i])
        lines(times, H[,i], col=clrs[8], lty = llty[i])
      }
    }
  })}
