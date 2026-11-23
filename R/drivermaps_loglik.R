
loglik1_sub <- function(vbetasub, data, y){
  lastidx <- length(vbetasub)
  y * (as.matrix(data) %*% vbetasub[1:(lastidx-1)] + vbetasub[lastidx])
}

loglik1sum <- function(vbeta, matrixlist){
  ll1 <- 0
  totalnttype <- length(matrixlist)
  for (j in 1:totalnttype){
    vbetasub <- convertbeta(j, vbeta, totalnttype)
    anno <- matrixlist[[j]][[1]]
    y <- matrixlist[[j]][[2]]
    ddmyn  <- anno[which(y>0)]
    if (dim(ddmyn)[1] == 0) next
    yn<- y[which(y>0)]
    ll1 <- ll1 + sum(loglik1_sub(vbetasub, ddmyn, yn))
  }
  ll1
}

loglik2 <- function(alpha, y_g_s, mu_g_s){
  # each gene has a prior
  (alpha + y_g_s)*log(alpha + mu_g_s)- lgamma(alpha + y_g_s)
}

loglik3 <- function(alpha, y_g, y_g_s){
  # y_g a vector of numbers of mutations in genes
  # y_g_s a vector of numbers of silent mutations in genes (prior data)
  lgamma(alpha + y_g + y_g_s)
}

loglik4 <- function(alpha, y_g, mu_g, y_g_s, mu_g_s){
  # mu_g is a function of beta for each gene
  # mu_g_s is a function of BM related beta for each gene (expected silent mutation number)
  (alpha + y_g + y_g_s) * log(alpha + mu_g + mu_g_s)
}

gene_mu_sub <- function(vbetasub, data, gene){
  # generate mu_g
  lastidx <- length(vbetasub)
  mu <- exp(as.matrix(data) %*% vbetasub[1:(lastidx-1)] + vbetasub[lastidx])
  mu <- data.table(mu)
  mu[,agg_var:= gene]
  aggregate_bysum(mu)
}

gene_mu <- function(vbeta,matrixlist){
  totalnttype <- length(matrixlist)
  mu_parts <- vector("list", totalnttype)
  for (j in 1:totalnttype){
    gene <- matrixlist[[j]][[3]]
    if (nrow(gene) > 0) {
      vbetasub <- convertbeta(j, vbeta, totalnttype)
      ddm <- matrixlist[[j]][[1]]
      mu_parts[[j]] <- gene_mu_sub(vbetasub, ddm, gene)
    }
  }
  mu_g <- data.table::rbindlist(mu_parts)
  aggregate_bysum(mu_g)
}

gene_y <- function(matrixlist){
  totalnttype <- length(matrixlist)
  y_parts <- vector("list", totalnttype)
  for (j in 1:totalnttype){
    y <- matrixlist[[j]][[2]]
    gene <- matrixlist[[j]][[3]]
    if (nrow(gene) > 0) {
      y_dt <- data.table(y)
      y_dt$agg_var <- gene
      y_parts[[j]] <- y_dt
    }
  }
  y_g <- data.table::rbindlist(y_parts)
  aggregate_bysum(y_g)
}


# pars in loglikfn: 1-totalnttype are beta_0t, last par is alpha,
# the second to last is beta_f0
loglikfn <- function(pars, matrixlist, y_g_s_in, mu_g_s_in, y_g_cache = NULL){
  vbeta <-pars[1: length(pars)-1]
  alpha <- pars[length(pars)]
  if (is.null(y_g_cache)) {
    y_g <- gene_y(matrixlist)
  } else {
    y_g <- y_g_cache
  }
  mu_g <- gene_mu(vbeta,matrixlist)
  y_g_s <- y_g_s_in[y_g][,1:2, with=F]
  y_g_s[is.na(y_g_s)] <- 0
  mu_g_s <- mu_g_s_in[y_g][,1:2, with=F]
  mu_g_s[is.na(mu_g_s)] <- 0
  ll <- loglik1sum(vbeta, matrixlist) + sum(loglik2(alpha, y_g_s$y, mu_g_s$V1)) +
    sum(loglik3(alpha, y_g$y, y_g_s$y)) - sum(loglik4(alpha, y_g$y, mu_g$V1, y_g_s$y, mu_g_s$V1))
  return(ll)
}

aggregate_bysum <- function(dat, xs="agg_var") {
  val_cols <- setdiff(names(dat), xs)
  result <- dat[, lapply(.SD, sum, na.rm = TRUE), by = xs, .SDcols = val_cols]
  data.table::setkeyv(result, xs)
  result
}

##' optifix. Optimise with fixed parameters
##'
##' its like optim, but with fixed parameters.
##'
##' specify a second argument 'fixed', a vector of TRUE/FALSE values.
##' If TRUE, the corresponding parameter in fn() is fixed. Otherwise its
##' variable and optimised over.
##'
##' The return thing is the return thing from optim() but with a couple of extra
##' bits - a vector of all the parameters and a vector copy of the 'fixed' argument.
##'
##' Written by Barry Rowlingson <b.rowlingson@lancaster.ac.uk> October 2011
##'
##' This file released under a CC By-SA license:
##' http://creativecommons.org/licenses/by-sa/3.0/
##'
##' and must retain the text: "Originally written by Barry Rowlingson" in comments.
##'
#' @title optifix. Optimise with fixed parameters
#' @description its like optim, but with fixed parameters.
#'
#' @param par A numeric vector of initial parameter values.
#' @param fixed A logical vector of the same length as \code{par}.
#'   \code{TRUE} indicates a parameter that remains fixed;
#'   \code{FALSE} indicates a parameter to be optimized.
#' @param fn The objective function to be minimized. It receives
#'   the full parameter vector, including fixed parameters.
#' @param gr An optional gradient function. It receives the full
#'   parameter vector.
#' @param ... Additional arguments passed through \code{optim()}
#'   to \code{fn} and \code{gr}, as applicable.
#' @param method The optimization method passed to \code{optim()}.
#' @param lower Lower parameter bounds passed to \code{optim()}.
#' @param upper Upper parameter bounds. This argument is present
#'   in the function interface but is not passed to \code{optim()}
#'   by the current implementation.
#' @param control A list of control parameters passed to \code{optim()}.
#' @param hessian Logical; whether to request a Hessian matrix
#'   from \code{optim()}.
#'
#' @return A list containing the results returned by \code{optim()},
#'   with two additional elements:
#'   \describe{
#'     \item{\code{fullpars}}{The complete parameter vector,
#'       including both optimized and fixed parameters.}
#'     \item{\code{fixed}}{The logical vector identifying
#'       which parameters were held fixed.}
#'   }
#'   The \code{par} element contains the optimized free parameters.
#'
#' @examples
#' # Minimize a quadratic function while fixing the second parameter.
#' fn <- function(p) {
#'   (p[1] - 3)^2 + (p[2] - 5)^2
#' }
#'
#' optifix_fun <- getFromNamespace("optifix", "diffdriver")
#' fit <- optifix_fun(
#'   par = c(0, 5),
#'   fixed = c(FALSE, TRUE),
#'   fn = fn,
#'   method = "BFGS"
#' )
#'
#' fit$fullpars
#' fit$value
optifix <- function(par, fixed, fn, gr = NULL, ...,
                    method = c("Nelder-Mead", "BFGS", "CG", "L-BFGS-B", "SANN"),
                    lower = -Inf, upper = Inf,
                    control = list(), hessian = FALSE){
  force(fn)
  force(fixed)
  .npar=length(par)
  .fixValues = par[fixed]

  .parStart = par[!fixed]

  .fn <- function(par,...){
    .par = rep(NA,sum(!fixed))
    .par[!fixed] = par
    .par[fixed] = .fixValues
    fn(.par,...)
  }

  if(!is.null(gr)){
    .gr <- function(par,...){
      .gpar = rep(NA,sum(!fixed))
      .gpar[!fixed] = par
      .gpar[fixed] = .fixValues
      gr(.gpar,...)[!fixed]
    }
  }else{
    .gr <- NULL
  }

  .opt = optim(.parStart,.fn,.gr,...,method=method,lower=lower,control=control,hessian=hessian)

  .opt$fullpars = rep(NA,sum(!fixed))
  .opt$fullpars[fixed]=.fixValues
  .opt$fullpars[!fixed]=.opt$par
  .opt$fixed = fixed
  return(.opt)
}



