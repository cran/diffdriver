## ----include = FALSE----------------------------------------------------------
knitr::opts_chunk$set(
  collapse = TRUE,
  comment = "#>",
  warning = FALSE, 
  message = FALSE
)

## -----------------------------------------------------------------------------
phenof = system.file("extdata/", "example_phenotypes.txt", package = "diffdriver")
pheno <- read.table(phenof, header = T)
head(pheno)

## -----------------------------------------------------------------------------
genef = system.file("extdata", "example_gene.txt", package = "diffdriver")
gene <- read.table(genef, header = F)
head(gene)

## -----------------------------------------------------------------------------
mutf = system.file("extdata/", "example_mutations.txt", package = "diffdriver")
mut <- read.table(mutf, header = T)
head(mut)

## -----------------------------------------------------------------------------
covf = system.file("extdata/", "example_covariates.txt", package = "diffdriver")
covariates <- read.table(covf, header = T)
head(covariates)

## -----------------------------------------------------------------------------
annodir = "/Volumes/Szhao/library/diffdriver_anno/annodir96"
list.files(annodir)

## -----------------------------------------------------------------------------
library(diffdriver)
set.seed(0)
output_dir <- "/tmp/diffdriver_output"

## ----eval=FALSE---------------------------------------------------------------
# res <- diffdriver(gene = gene, mut= mut, pheno = pheno, anno_dir = "/Volumes/Szhao/library/diffdriver_anno/annodir96", k=6, totalnttype = 96, BMRmode = "signature", output_dir = output_dir, output_prefix = "testdiffdriver_sig")
# res

## ----eval=FALSE---------------------------------------------------------------
# res <- diffdriver(gene = gene, mut= mut, pheno = pheno,  anno_dir = "/Volumes/Szhao/library/diffdriver_anno/annodir96", totalnttype = 96, BMRmode = "regular", output_dir = output_dir, output_prefix = "testdiffdriver_reg")
# res

## ----eval=FALSE---------------------------------------------------------------
# res_cov <- diffdriver(gene = gene, mut= mut, pheno = pheno, covariates = covariates, anno_dir = "/Volumes/Szhao/library/diffdriver_anno/annodir96", k=6, totalnttype = 96, BMRmode = "signature", output_dir = output_dir, output_prefix = "testdiffdriver_cov")
# res_cov

## ----plot, eval=FALSE---------------------------------------------------------
# diffdriver::plot_mut(gene_name = "PIK3CA", mut= mut, pheno = pheno, totalnttype = 9, anno_dir = "/Volumes/Szhao/library/diffdriver_anno/annodir9")

## ----plot-show, echo=FALSE, out.width="100%", fig.alt="plot_mut output for PIK3CA: phenotype, Nonsyn, LoF, Cons. and total mutation burden per sample"----
knitr::include_graphics("img/plot_mut_PIK3CA.png")

