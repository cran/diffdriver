
get_pi <- function(alpha, e, cov = NULL){
  # alpha = c(intercept, beta_e, beta_cov1, beta_cov2, ...)
  alpha0 <- alpha[1]
  alpha1 <- alpha[2]
  if (is.null(cov)){
    # no covariates: preserve original behavior
    if (alpha0>10 | alpha1>10){
      return(p=1)
    }
    else{
      p=exp(alpha0 + alpha1 * e)/(1 + exp(alpha0 + alpha1 * e))
    }
  } else {
    eta <- alpha0 + alpha1 * e + as.vector(cov %*% alpha[-(1:2)])
    p <- stats::plogis(eta) # numerically stable logistic
    return(p)
  }
}


q_pos <- function(b, zpost, rate.s0, mut, mutidx,ll.n){
  ll.s <- get_ll_s(b,mut,mutidx, rate.s0)
  q <- sum(zpost[ ,1] * ll.s + zpost[ ,2] * ll.n)
  return(q)
}

dd_loglik <- function(p, rate.s0, ll.n, mutidx, mut, e, cov = NULL){
  beta0 <- p[1]
  alpha <- p[-1]
  pi <- get_pi(alpha, e, cov)
  ll.s <- get_ll_s(beta0, mut,mutidx, rate.s0)
  ll <- sum(log(pi * exp(ll.s) + (1-pi) * exp(ll.n)))
  ll
}


get_ll_s <- function(b, mut, mutidx, rate_s0){
  rate_s <- rate_s0 * exp(b)
  rmtx <- -rate_s
  rmtx[mutidx] <- mut[mutidx]*log(rate_s[mutidx]) - rate_s[mutidx]
  # log likelihood for each sample under selection
  colSums(rmtx)
}


dd_EM_update <- function(p, rate.n, rate.s0, ll.n, mutidx,type = c("null", "alt"),mut,e, cov = NULL){
  # p: beta0, alpha (alpha = intercept, beta_e, beta_cov...)
  beta0 <- p[1]
  alpha <- p[-1]

  # update z_i
  ll.s <- get_ll_s(b=beta0,mut=mut,mutidx=mutidx, rate_s0=rate.s0)
  pi <- get_pi(alpha=alpha, e=e, cov=cov)
  zpost <- cbind(pi * exp(ll.s) , (1-pi) * exp(ll.n)) # 1st column selection, 2nd column neutral
  zpost <- zpost/rowSums(zpost)

  # update beta0
  suppressWarnings(res <- optim(1, q_pos, zpost = zpost, rate.s0 = rate.s0, mut=mut,ll.n = ll.n, mutidx=mutidx, control=list(fnscale=-1))) # init with beta0 = 1.
  beta0 <- res$par

  # update alpha: logistic regression of zpost on the phenotype and covariates.
  # null model excludes the phenotype e (its coefficient is fixed to 0);
  # both models include the covariates so the LRT keeps df = 1.
  if (type == "null"){
    if (is.null(cov)){
      lg.x <- rep(1, ncol(mut))
      suppressWarnings(alpha <- brglm::brglm(zpost~ lg.x,family="binomial")$coefficients)
      alpha <- c(alpha[1], 0)
    } else {
      suppressWarnings(coef <- brglm::brglm(zpost ~ cov, family="binomial")$coefficients)
      alpha <- c(coef[1], 0, coef[-1]) # insert 0 for the phenotype coefficient
    }
  }
  if (type == "alt"){
    if (is.null(cov)){
      lg.x <- e
      suppressWarnings(alpha <- brglm::brglm(zpost~ lg.x,family="binomial")$coefficients)
    } else {
      desmat <- cbind(e, cov) # columns: phenotype then covariates
      suppressWarnings(alpha <- brglm::brglm(zpost ~ desmat, family="binomial")$coefficients)
    }
  }

  pnew <- c(beta0, alpha)

  return(pnew)
}


dd_EM_ordinary <- function(beta0 = 0, alpha = c(0,0), rate.n, rate.s0, ll.n, mutidx, type = c("null", "alt"), maxit = 100, tol = 1e-3,mut,e, cov = NULL){
  ll_rec <- rep(0, maxit)
  p_rec <- NULL

  # initialize
  p <- c(beta0, alpha)

  for (i in 1:maxit){
    ll <- dd_loglik(p=p, rate.s0=rate.s0, ll.n=ll.n, mutidx=mutidx, mut=mut, e=e, cov=cov)
    ll_rec[i] <- ll
    message("iteration ", i, "; loglikelihood: ", ll)
    pnew <- dd_EM_update(p, rate.n, rate.s0, ll.n, mutidx, type = type,mut=mut,e=e, cov=cov)
    p_rec <- rbind(p_rec, pnew)

    if  (dist(rbind(pnew, p)) < tol){
      break
    }
    p <- pnew
  }

  return(list("loglikelihood" = ll, "beta0" = p[1], "alpha" = p[-1], "loglik_rec" = ll_rec, "param_rec" = p_rec))
}



dd_squarEM <- function(beta0 = 0, alpha = c(0,0), rate.n, rate.s0, ll.n,mutidx, type = c("null", "alt"), mut,e, cov = NULL, maxit = 100, tol = 1e-3){

  p <- c(beta0, alpha)

  # EM
  res <- SQUAREM::squarem(p=p, rate.n = rate.n, rate.s0=rate.s0, ll.n=ll.n, mutidx=mutidx, type = type,mut=mut,e=e, cov=cov, fixptfn=dd_EM_update, control=list(tol=tol, maxiter = maxit))
  p <- res$par
  ll <- dd_loglik(p=p, rate.s0=rate.s0, ll.n=ll.n, mutidx=mutidx,mut=mut,e=e, cov=cov)

  return(list("loglikelihood" = ll, "beta0" = p[1], "alpha" = p[-1]))
}

#' @title diffDriver model
#' @description Fit the DiffDriver model for a single gene, incorporating
#'   both sample-level phenotype information and position-level functional
#'   annotations. The position-level functional effects are supplied as
#'   inputs, while model parameters describing selection and the phenotype
#'   effect are estimated using an expectation-maximization (EM) algorithm
#'   with SQUAREM acceleration. The model tests whether the phenotype is
#'   associated with positive selection, optionally adjusting for
#'   sample-level covariates.
#'
#' @param mut A matrix of mutation status indicators (0 or 1), with rows
#'   corresponding to mutation positions and columns to samples.
#'   Rows sharing the same label are aggregated during model fitting.
#' @param e A numeric vector of sample-level phenotype values, aligned
#'   with the columns of \code{mut}.
#' @param mr A matrix of log-scale background mutation rates for each
#'   mutation position and sample, not dependent on the sample-level
#'   phenotype factor. It has the same dimensions as \code{mut}.
#' @param fe A vector of log-scale increases in mutation rate due to
#'   position-level functional effects, aligned with the rows of
#'   \code{mut} and \code{mr}. The model uses \code{exp(fe)} to adjust
#'   the background mutation rate before estimating selection effects.
#' @param label A vector or factor of length \code{nrow(mut)} identifying
#'   mutation-position rows to be grouped. Mutation counts and mutation
#'   rates are summed within each group before model fitting.
#' @param cov an optional numeric matrix of sample-level covariates (e.g. age, sex),
#'  with rows matching the columns (samples) of \code{mut}. When supplied, the covariates
#'  are added to the logistic regression of the EM responsibilities under both the null and
#'  alternative models, so the phenotype effect is tested conditional on the covariates.
#'  Default \code{NULL} (no covariates).
#' @param ... Additional arguments passed to \code{dd_squarEM()},
#'   including \code{maxit} (maximum iterations) and \code{tol}
#'   (convergence tolerance).
#'
#' @return A list containing:
#'   \describe{
#'     \item{\code{pvalue}}{Likelihood-ratio test p-value comparing
#'       the null and alternative models for the phenotype effect.}
#'     \item{\code{res.null}}{Null-model fitting results, including
#'       \code{loglikelihood}, \code{beta0}, and \code{alpha}.}
#'     \item{\code{res.alt}}{Alternative-model fitting results,
#'       including \code{loglikelihood}, \code{beta0}, and
#'       \code{alpha}.}
#'   }
#' @examples
#' # Synthetic mutation matrix: rows are positions and columns are samples.
#' mut <- matrix(0, nrow = 6, ncol = 20)
#'
#' mut[1, 1] <- 1
#' mut[2, 5] <- 1
#' mut[c(1, 2), 11] <- 1
#' mut[c(2, 3), 12] <- 1
#' mut[c(3, 4), 13] <- 1
#' mut[c(4, 5), 14] <- 1
#' mut[c(5, 6), 15] <- 1
#' mut[c(1, 6), 16] <- 1
#' mut[c(1, 3), 17] <- 1
#' mut[c(2, 4), 18] <- 1
#' mut[c(3, 5), 19] <- 1
#' mut[c(4, 6), 20] <- 1
#'
#' e <- c(rep(0, 10), rep(1, 10))
#'
#' # Mutation rates and functional effects are on the log scale.
#' mr <- matrix(log(0.002), nrow = nrow(mut), ncol = ncol(mut))
#' fe <- rep(log(3), nrow(mut))
#'
#' # Each row represents a separate mutation position.
#' label <- factor(seq_len(nrow(mut)))
#'
#' result <- ddmodel(mut, e, mr, fe, label = label)
#' result$pvalue
#'
#' # Adjust for two sample-level covariates.
#' cov_matrix <- cbind(
#'   age = rep(c(-1, 0, 1, 0, -1), 4),
#'   sex = rep(c(0, 1), 10)
#' )
#'
#' result_cov <- ddmodel(
#'   mut, e, mr, fe,
#'   label = label,
#'   cov = cov_matrix
#' )
#' result_cov$pvalue
#' @export
ddmodel <- function(mut, e, mr, fe, label, cov = NULL, ...){
  rate.n <- exp(mr)
  rate.s0 <- exp(fe) * rate.n

  ## aggregate the duplicate rows
  rate.n <- aggregate(rate.n,by=list(label),sum,na.rm=T)[,-c(1)]
  rate.s0 <- aggregate(rate.s0,by=list(label),sum,na.rm=T)[,-c(1)]
  mut <- aggregate(as.matrix(mut),by=list(label),sum,na.rm=T)[,-c(1)]
  mutidx <- which(mut!=0, arr.ind = T)

  ## Parameter estimation based on Poisson likelihood

  ll.n <- colSums(mut*log(rate.n)-rate.n)

  # initialize
  # bi=(nrow(mutidx) - sum(rate.n)/sum(rate.s0)
  #beta0.init <- ifelse( bi>0, log(bi),rnorm(1))
  beta0.init <- 0
  ncov <- if (is.null(cov)) 0 else ncol(cov)
  alpha.init <- rep(0, 2 + ncov) # intercept, phenotype, one per covariate
  res.null <- dd_squarEM(beta0 = beta0.init, alpha = alpha.init, rate.n = rate.n, rate.s0 = rate.s0, ll.n=ll.n,mutidx=mutidx, type = "null",mut=mut,e=e, cov=cov, ...)

  res.alt <- dd_squarEM(beta0 = beta0.init, alpha = alpha.init, rate.n = rate.n, rate.s0 = rate.s0, ll.n=ll.n,mutidx=mutidx, type = "alt",mut=mut,e=e, cov=cov, ...)

  ## Get p value

  teststat<- -2*(res.null$loglikelihood - res.alt$loglikelihood)
  pvalue <- pchisq(teststat, df=1, lower.tail=FALSE)
  res <- list("pvalue"=pvalue, "res.null" = res.null, "res.alt"=res.alt)
  return(res)
}



#' @title diffDriver model only for binary phenotype.
#' @description This function uses the model as cmodel.frac,
#'  but generalizes to take more than 1 functional categories.
#'  This model is applied on data of a single gene
#' @param mut a matrix of mutation status 0 or 1
#' @param e a vector,phenotype of each sample,
#'  should match the columns of \code{mut} and \code{bmr}
#' @param bmr a matrix, background mutation rate of each sample at each mutation (log scale)
#' @param fe a vector, increased mutation rate at each mutation, due to functional effect (log scale),
#'  should match the rows of \code{mut} and \code{bmr}
#' @return A list with the following elements:
#' \describe{
#'   \item{\code{pvalue}}{The likelihood-ratio test p-value comparing the null and
#'   alternative binary-phenotype models.}
#'   \item{\code{null.eta0}}{The fitted null-model parameter.}
#'   \item{\code{alt.eta}}{The fitted alternative-model parameters for the two
#'   phenotype groups.}
#'   \item{\code{null.ll}}{The maximized log-likelihood under the null model.}
#'   \item{\code{alt.ll}}{The maximized log-likelihood under the alternative model.}
#'   \item{\code{all}}{A named numeric vector containing \code{pvalue},
#'   \code{null_para}, \code{e=0}, \code{e=1}, \code{null_likelihood}, and
#'   \code{alt_likelihood}.}
#' }
#'
#' @examples
#' # Synthetic mutation matrix: rows are positions and columns are samples.
#' mut <- matrix(
#'   c(
#'     1, 0, 0, 0, 0, 0, 1, 0,
#'     0, 0, 0, 1, 0, 0, 0, 0,
#'     0, 1, 0, 0, 0, 0, 0, 1
#'   ),
#'   nrow = 3,
#'   byrow = TRUE
#' )
#' e <- c(0, 0, 0, 0, 1, 1, 1, 1)
#' # Background mutation rates and functional effects are on the log scale.
#' bmr <- matrix(log(0.001), nrow = nrow(mut), ncol = ncol(mut))
#' fe <- log(c(2, 2, 2))
#'
#' result <- ddmodel_binary(mut, e, bmr, fe)
#' result$pvalue
#' @export
ddmodel_binary <- function(mut, e, bmr, fe){

  fe <- exp(fe)
  bmr <- exp(bmr)
  mut.t <- t(mut)
  mut <- as.matrix(mut)
  mut.t <-  as.matrix(mut.t)

  lln <- function(eta){
    # log likelihood under null
    b.pi <- exp(eta) * (fe - 1) * bmr + bmr
    b.pi[b.pi <= 0] <- 1e-8
    b.pi[b.pi >= 1] <- 1 - 1e-8
    llmtx <- (1- mut) * log(1 - b.pi) + mut * log(b.pi)
    ll <- sum(llmtx,na.rm=T)
    return(ll)
  }

  lla <- function(eta){
    # log likelihood under alt
    eta0 <- eta[1]
    eta1 <- eta[2]
    b.pi0 <- t(exp(eta0) * (fe - 1) * bmr + bmr)
    b.pi1 <- t(exp(eta1) * (fe - 1) * bmr + bmr)
    b.pi0[b.pi0 <= 0] <- 1e-8
    b.pi1[b.pi1 <= 0] <- 1e-8
    b.pi0[b.pi0 >= 1] <- 1 - 1e-8
    b.pi1[b.pi1 >= 1] <- 1 - 1e-8
    b.pi <-  b.pi0 + e * (b.pi1- b.pi0)
    llmtx <- (1- mut.t) * log(1- b.pi) + mut.t * log(b.pi)
    ll <- sum(llmtx,na.rm=T)
    return(ll)
  }
  suppressWarnings(resn <- optim(0, lln, method="Nelder-Mead", control=list(fnscale=-1))) # BFGS has Error: non-finite finite-difference value [2]
  suppressWarnings(resa <- optim(c(0,0), lla, method="Nelder-Mead", control=list(fnscale=-1)))
  probnull <- mean(exp(resn$par)*(fe-1)*bmr+bmr)
  probalt1 <- mean(exp(resa$par[1])*(fe-1)*bmr+bmr)
  probalt2 <- mean(exp(resa$par[2])*(fe-1)*bmr+bmr)

  teststat<- -2*(resn$value-resa$value)
  pvalue <- pchisq(teststat,df=1,lower.tail=FALSE)
all<- c(pvalue,resn$par,resa$par,resn$value,resa$value)
names(all)=c("pvalue","null_para","e=0","e=1","null_likelihood","alt_likelihood")
  res <- list("pvalue"=pvalue, "null.eta0" = resn$par, "alt.eta"=resa$par, "null.ll"= resn$value, "alt.ll" = resa$value,"all"=all)
  return(res)
}


#' @title diffDriver model only for binary phenotype, assuming bmr the same across samples.
#' @description This function uses the model as cmodel.frac,
#'  but generalizes to take more than 1 functional categories.
#'  This model is applied on data of a single gene. This should give the same results as ddmodel_binary defined above.
#' @param mut a matrix of mutation status 0 or 1
#' @param e a vector,phenotype of each sample,
#'  should match the columns of \code{mut} and \code{bmr}
#' @param bmr a matrix, background mutation rate of each sample at each mutation (log scale), as we assume bmr the same across samples, only the first column will be used.
#' @param fe a vector, increased mutation rate at each mutation, due to functional effect (log scale),
#'  should match the rows of \code{mut} and \code{bmr}
#' @return A list with the following elements:
#' \describe{
#'   \item{\code{pvalue}}{The likelihood-ratio test p-value comparing the null and
#'   alternative binary-phenotype models.}
#'   \item{\code{null.eta0}}{The fitted null-model parameter.}
#'   \item{\code{alt.eta}}{The fitted alternative-model parameters for the two
#'   phenotype groups.}
#'   \item{\code{null.ll}}{The maximized log-likelihood under the null model.}
#'   \item{\code{alt.ll}}{The maximized log-likelihood under the alternative model.}
#' }
#'
#' @examples
#' # Synthetic mutation matrix: rows are positions and columns are samples.
#' mut <- matrix(
#'   c(
#'     1, 0, 0, 0, 0, 0, 1, 0,
#'     0, 0, 0, 1, 0, 0, 0, 0,
#'     0, 1, 0, 0, 0, 0, 0, 1
#'   ),
#'   nrow = 3,
#'   byrow = TRUE
#' )
#' e <- c(0, 0, 0, 0, 1, 1, 1, 1)
#' # Background mutation rates and functional effects are on the log scale.
#' bmr <- matrix(log(0.001), nrow = nrow(mut), ncol = ncol(mut))
#' fe <- log(c(2, 2, 2))
#'
#' result <- ddmodel_binary_simple(mut, e, bmr, fe)
#' result$pvalue
#' @export
ddmodel_binary_simple <- function(mut, e, bmr, fe){

  fe <- exp(fe)
  bmr <- exp(bmr)
  mut <- as.matrix(mut)

  mutpos <- rowSums(mut)
  npos <- ncol(mut) - mutpos
  mutpos.e0 <- rowSums(mut[, e==0])
  npos.e0 <- ncol(mut[, e==0]) -  mutpos.e0
  mutpos.e1 <- rowSums(mut[, e==1])
  npos.e1 <- ncol(mut[, e==1]) - mutpos.e1
index0=min(which(e==0))
index1=min(which(e==1))


  lln <- function(eta){
    # log likelihood under null
    b.pi0 <- exp(eta) * (fe - 1) * bmr[,index0] + bmr[,index0]
    b.pi1 <- exp(eta) * (fe - 1) * bmr[,index1] + bmr[,index1]


    b.pi0[b.pi0 <= 0] <- 1e-8
    b.pi0[b.pi0 >= 1] <- 1 - 1e-8
    b.pi1[b.pi1 <= 0] <- 1e-8
    b.pi1[b.pi1 >= 1] <- 1 - 1e-8

    llmtx0 <- npos.e0 * log(1- b.pi0) + mutpos.e0 * log(b.pi0)
    llmtx1 <- npos.e1 * log(1- b.pi1) + mutpos.e1 * log(b.pi1)
    ll <- sum(llmtx0,na.rm=T)+sum(llmtx1,na.rm=T)
    return(ll)
  }


  lla <- function(eta){
    # log likelihood under alt
    eta0 <- eta[1]
    eta1 <- eta[2]
    index0=min(which(e==0))
    index1=min(which(e==1))
    b.pi0 <- t(exp(eta0) * (fe - 1) * bmr[,index0] + bmr[,index0])
    b.pi1 <- t(exp(eta1) * (fe - 1) * bmr[,index1] + bmr[,index1])
    b.pi0[b.pi0 <= 0] <- 1e-8
    b.pi1[b.pi1 <= 0] <- 1e-8
    b.pi0[b.pi0 >= 1] <- 1 - 1e-8
    b.pi1[b.pi1 >= 1] <- 1 - 1e-8
    llmtx0 <- npos.e0 * log(1- b.pi0) + mutpos.e0 * log(b.pi0)
    llmtx1 <- npos.e1 * log(1- b.pi1) + mutpos.e1 * log(b.pi1)
    ll <- sum(llmtx0) + sum(llmtx1)
    return(ll)
  }

  suppressWarnings(resn <- optim(0, lln, method="Nelder-Mead", control=list(fnscale=-1))) # BFGS has Error: non-finite finite-difference value [2]
  suppressWarnings(resa <- optim(c(0,0), lla, method="Nelder-Mead", control=list(fnscale=-1)))

  teststat<- -2*(resn$value-resa$value)
  pvalue <- pchisq(teststat,df=1,lower.tail=FALSE)
  res <- list("pvalue"=pvalue, "null.eta0" = resn$par, "alt.eta"=resa$par, "null.ll"= resn$value, "alt.ll" = resa$value)
  return(res)
}


# note this version does not estimate beta. It doesn't use EM, but use optim to estimate alpha.
ddmodel_conti_simple <- function(mut, e, bmr, fe){

  fe <- exp(fe)
  bmr <- exp(bmr)
  mut <- as.matrix(mut)
  mut1=data.frame()
  mut0=data.frame()
  aa=data.frame()
  ubmr=unique(bmr)[,1]
  n=ncol(bmr)

  for (i in l:length(ubmr)){
    index=which(bmr[,1]==ubmr[i])
    ife=fe[index]
    ufe=unique(ife)
    for (j in 1:length(ufe)){
      index=which(bmr[,1]==ubmr[i] & fe==ufe[j] )
      imut=mut[index,]
      mut1=rbind(mut1,rowSums(imut))
      mut0=rbind(mut0,nrow(imut)-rowSums(imut))
      aa=rbind(aa,c(ubmr[i],ubmr[i]*ufe[j]))
    }
  }

  lln <- function(eta){
    # log likelihood under null
    b.pi0 <- aa[,1]^mut1*(1-aa[,1])^mut0
    b.pi1 <- aa[,2]^mut1*(1-aa[,2])^mut0


    b.pi0[b.pi0 <= 0] <- 1e-8
    b.pi0[b.pi0 >= 1] <- 1 - 1e-8
    b.pi1[b.pi1 <= 0] <- 1e-8
    b.pi1[b.pi1 >= 1] <- 1 - 1e-8
    pi= exp(eta)/(1+exp(eta))
    ll <- sum(log(b.pi0+b.pi1),na.rm=T)
    return(ll)
  }


  lla <- function(eta){
    # log likelihood under alt
    eta0 <- eta[1]
    eta1 <- eta[2]
    index0=min(which(e==0))
    index1=min(which(e==1))
    b.pi0 <- t(exp(eta0) * (fe - 1) * bmr[,index0] + bmr[,index0])
    b.pi1 <- t(exp(eta1) * (fe - 1) * bmr[,index1] + bmr[,index1])
    b.pi0[b.pi0 <= 0] <- 1e-8
    b.pi1[b.pi1 <= 0] <- 1e-8
    b.pi0[b.pi0 >= 1] <- 1 - 1e-8
    b.pi1[b.pi1 >= 1] <- 1 - 1e-8
    llmtx0 <- npos.e0 * log(1- b.pi0) + mutpos.e0 * log(b.pi0)
    llmtx1 <- npos.e1 * log(1- b.pi1) + mutpos.e1 * log(b.pi1)
    ll <- sum(llmtx0,na.rm=T) + sum(llmtx1,na.rm=T)
    return(ll)
  }

  suppressWarnings(resn <- optim(0, lln, method="Nelder-Mead", control=list(fnscale=-1))) # BFGS has Error: non-finite finite-difference value [2]
  suppressWarnings(resa <- optim(c(0,0), lla, method="Nelder-Mead", control=list(fnscale=-1)))

  teststat<- -2*(resn$value-resa$value)
  pvalue <- pchisq(teststat,df=1,lower.tail=FALSE)
  res <- list("pvalue"=pvalue, "null.eta0" = resn$par, "alt.eta"=resa$par, "null.ll"= resn$value, "alt.ll" = resa$value)
  return(res)
}


