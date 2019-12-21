#' Estimate parameter.
#' 
#' Estimate parameter from fitted model.
#'
#' @param object  fitted model
#' @param pars    names of parameters to estimate
#' @export
estimate <- function(object, pars, ...) {
  UseMethod("estimate");
}

