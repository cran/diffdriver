#' @title Gene-Level Multiple Linear Regression
#' @description Perform gene-level linear regression to assess the
#'   association between mutation status and a numeric phenotype,
#'   optionally adjusting for sample-level covariates. Mutation status
#'   is defined as 1 if a sample has at least one mutation in the gene,
#'   and 0 otherwise.
#'
#' @param mut A numeric matrix of mutation counts or indicators,
#'   with rows corresponding to mutation positions and columns
#'   corresponding to samples.
#' @param e A numeric phenotype vector, with one value for each
#'   column of \code{mut}.
#' @param covariates Optional sample-level covariate values included
#'   in the linear regression model, aligned with the columns of
#'   \code{mut}. The default is a vector of ones, which does not
#'   introduce an additional varying covariate.
#'
#' @return A list containing:
#'   \describe{
#'     \item{\code{res}}{The summary of the fitted linear regression
#'       model \code{lm(e ~ dstatus + covariates)}.}
#'     \item{\code{pvalue}}{The p-value for the mutation-status
#'       coefficient \code{dstatus}.}
#'   }
#'
#' @examples
#' # Synthetic mutation matrix: rows are positions and columns are samples.
#' mut <- matrix(
#'   c(
#'     1, 0, 0, 1, 0, 0,
#'     0, 1, 0, 0, 1, 0
#'   ),
#'   nrow = 2,
#'   byrow = TRUE
#' )
#' e <- c(0, 0, 0, 1, 1, 1)
#'
#' # Linear regression without additional varying covariates.
#' result <- mlr(mut, e)
#' result$pvalue
#'
#' # Linear regression adjusting for a sample-level covariate.
#' covariates <- c(0, 1, 0, 0, 1, 0)
#' result_cov <- mlr(mut, e, covariates = covariates)
#' result_cov$pvalue
#' @export
mlr <- function(mut, e,covariates=rep(1,length(e))){
  # multilinear regression on gene level
  dstatus <- colSums(mut)
 dstatus[which(dstatus>0)] <- 1
  mlrfit <- lm(e ~ dstatus+covariates)
  mlrres <- summary(mlrfit)
  res <- list("res" = mlrres, "pvalue" = mlrres$coefficients[2,4])
  return(res)
}

#' @title Gene-Level Multiple Linear Regression Adjusting for Total Mutation Count
#' @description Perform gene-level linear regression to assess the
#'   association between mutation status and a numeric phenotype,
#'   adjusting for the total number of mutations per sample.
#'   Mutation status is defined as 1 if a sample has at least one
#'   mutation in the gene, and 0 otherwise.
#'
#' @param mut A numeric matrix of mutation counts or indicators,
#'   with rows corresponding to mutation positions and columns
#'   corresponding to samples.
#' @param e A numeric phenotype vector, with one value for each
#'   column of \code{mut}.
#' @param nmut A numeric vector containing the total number of
#'   mutations for each sample, aligned with the columns of
#'   \code{mut}.
#' @param covariates An optional argument for additional covariates.
#'   The default value \code{1} indicates no additional varying
#'   covariate. Sample-level covariate vectors are not supported
#'   by the current implementation.
#'
#' @return A list containing:
#'   \describe{
#'     \item{\code{res}}{The summary of the fitted linear regression
#'       model \code{lm(e ~ dstatus + nmut + covariates)}.}
#'     \item{\code{pvalue}}{The p-value for the mutation-status
#'       coefficient \code{dstatus}, after adjusting for total
#'       mutation count.}
#'   }
#'
#' @examples
#' # Synthetic mutation matrix: rows are positions and columns are samples.
#' mut <- matrix(
#'   c(
#'     1, 0, 0, 1, 0, 0,
#'     0, 1, 0, 0, 1, 0
#'   ),
#'   nrow = 2,
#'   byrow = TRUE
#' )
#' e <- c(0, 0, 0, 1, 1, 1)
#'
#' # Synthetic per-sample total mutation counts.
#' nmut <- c(3, 4, 5, 6, 7, 8)
#'
#' result <- mlr.v2(mut, e, nmut)
#' result$pvalue
#' @export
mlr.v2 <- function(mut, e, nmut,covariates=1){
  # multilinear regression adjusting for mutation rate
  # nmut is number of mutations per sample
  if(covariates==1){
    covariates=rep(1,length(e))
  }

  dstatus <- colSums(mut)
 dstatus[which(dstatus>0)] <- 1
  #dstatus <- as.factor(dstatus)
  mlrfit <- lm(e ~ dstatus + nmut +covariates)
  mlrres <- summary(mlrfit)
  res <- list("res" = mlrres, "pvalue" = mlrres$coefficients[2,4])
  return(res)
}

#' @title Gene-Level Binomial Test
#' @description Perform a gene-level binomial test comparing mutation
#'   counts between two phenotype groups. The expected proportion of
#'   mutations in the group coded as 1 is determined by the proportion
#'   of samples in that group.
#'
#' @param mut A numeric matrix of mutation counts or indicators,
#'   with rows corresponding to mutation positions and columns
#'   corresponding to samples.
#' @param e A binary phenotype or group indicator containing 0 and 1,
#'   with one value for each column of \code{mut}.
#'
#' @return A list containing:
#'   \describe{
#'     \item{\code{pvalue}}{The p-value from a binomial test comparing
#'       the total mutation counts in the two phenotype groups,
#'       using their relative sample sizes to determine the
#'       expected proportion.}
#'   }
#'
#' @examples
#' # Synthetic mutation matrix: rows are positions and columns are samples.
#' mut <- matrix(
#'   c(
#'     1, 0, 0, 1, 0, 0,
#'     0, 1, 0, 0, 1, 0
#'   ),
#'   nrow = 2,
#'   byrow = TRUE
#' )
#' e <- c(0, 0, 0, 1, 1, 1)
#'
#' result <- genebinom(mut, e)
#' result$pvalue
#' @export
genebinom <- function(mut, e){
  # binom on gene level
  mu.c <- length(e[e==1])
  mu.n <- length(e[e==0])
  gmutc <- sum(mut[,e==1])
  gmutn <- sum(mut[,e==0])
  res <- list("pvalue" = binom.test(gmutc, gmutn + gmutc, p=mu.c/(mu.c+mu.n))$p.value)
  return(res)
}

#' @title Gene-Level Logistic Regression
#' @description Perform gene-level logistic regression to assess the
#'   association between mutation status and a binary phenotype,
#'   optionally adjusting for sample-level covariates. Mutation status
#'   is defined as 1 if a sample has at least one mutation in the gene,
#'   and 0 otherwise.
#'
#' @param mut A numeric matrix of mutation counts or indicators,
#'   with rows corresponding to mutation positions and columns
#'   corresponding to samples.
#' @param e A binary phenotype vector containing 0 and 1,
#'   with one value for each column of \code{mut}.
#' @param covariates Optional sample-level covariates included in
#'   the logistic regression model, aligned with the columns of
#'   \code{mut}. The default is a vector of ones, which does not
#'   introduce an additional varying covariate.
#'
#' @return A list containing:
#'   \describe{
#'     \item{\code{res}}{The summary of the fitted logistic
#'       regression model \code{glm(e ~ dstatus + covariates,
#'       family = binomial(link = "logit"))}.}
#'     \item{\code{pvalue}}{The p-value for the mutation-status
#'       coefficient \code{dstatus}.}
#'   }
#'
#' @examples
#' # Synthetic mutation matrix: rows are positions and columns are samples.
#' mut <- matrix(
#'   c(
#'     1, 0, 0, 1, 0, 0,
#'     0, 1, 0, 0, 1, 0
#'   ),
#'   nrow = 2,
#'   byrow = TRUE
#' )
#' e <- c(0, 0, 0, 1, 1, 1)
#'
#' # Logistic regression without additional varying covariates.
#' result <- genelr(mut, e)
#' result$pvalue
#'
#' # Logistic regression adjusting for a sample-level covariate.
#' covariates <- c(0, 1, 0, 0, 1, 0)
#' result_cov <- genelr(mut, e, covariates = covariates)
#' result_cov$pvalue
#' @export
genelr <- function(mut, e,covariates=rep(1,length(e))){
  # logistic regression on gene level
  dstatus <- colSums(mut)
  dstatus[which(dstatus>0)] <- 1
  #if (all(covariates==1)){covariates=rep(1,length(e))}
  glrfit <- glm(e ~ dstatus+ covariates, family = binomial(link = "logit"))
  #glrfit <- glm(e ~ dstatus, family = binomial(link = "logit"))
  glrres <- summary(glrfit)
  res <- list("res" = glrres, "pvalue" = glrres$coefficients[2,4])
  return(res)
}

#' @title Gene-Level Fisher's Exact Test
#' @description Perform a gene-level Fisher's exact test using the
#'   total mutation counts and sample counts from two phenotype groups.
#'   The function constructs a 2-by-2 table from these counts and
#'   obtains the p-value using \code{fisher.test()}.
#'
#' @param mut A numeric matrix of mutation counts or indicators,
#'   with rows corresponding to mutation positions and columns
#'   corresponding to samples.
#' @param e A binary phenotype or group indicator containing 0 and 1,
#'   with one value for each column of \code{mut}.
#'
#' @return A list containing:
#'   \describe{
#'     \item{\code{pvalue}}{The p-value from the gene-level
#'       Fisher's exact test.}
#'     \item{\code{count}}{A numeric vector
#'       \code{c(gmutc, gmutn, mu.c, mu.n)}, where
#'       \code{gmutc} and \code{gmutn} are the total mutation
#'       counts in groups 1 and 0, respectively, and
#'       \code{mu.c} and \code{mu.n} are the corresponding
#'       numbers of samples.}
#'   }
#'
#' @examples
#' # Synthetic mutation matrix: rows are positions and columns are samples.
#' mut <- matrix(
#'   c(
#'     1, 0, 0, 1, 0, 0,
#'     0, 1, 0, 0, 1, 0
#'   ),
#'   nrow = 2,
#'   byrow = TRUE
#' )
#' e <- c(0, 0, 0, 1, 1, 1)
#'
#' result <- genefisher(mut, e)
#' result$pvalue
#' result$count
#' @export
genefisher <- function(mut, e){
  # fisher's test on gene level
  mu.c <- length(e[e==1])
  mu.n <- length(e[e==0])
  gmutc <- sum(mut[,e==1])
  gmutn <- sum(mut[,e==0])
  res <- list("pvalue" = fisher.test(matrix(c(gmutc, gmutn,mu.c, mu.n), ncol=2))$p.value, "count" = c(gmutc, gmutn, mu.c, mu.n))
  return(res)
}
