
#' @title Plot Phenotype, Mutation, and Annotation Summaries for a Gene Across Samples
#' @description Visualize sample-level phenotype values, mutation counts,
#'   and functional mutation annotations for a selected gene.
#'   The function draws a series of bar plots on the current graphics
#'   device using the supplied mutation and phenotype data.
#'
#' @param gene_name A character string specifying the gene to plot.
#' @param mut A mutation data table containing sample identifiers
#'   and mutation information, including chromosome, position,
#'   reference allele, and alternative allele.
#' @param pheno A table of sample-level phenotype or context data
#'   corresponding to the mutation data.
#' @param totalnttype The number of nucleotide context types used
#'   for the annotation data. Default is \code{96}.
#' @param anno_dir Directory containing the positional annotation
#'   files required by \code{prep_positional_data()}.
#'   Default is the current working directory.
#' @param output_prefix Prefix passed to the positional data
#'   preprocessing function. Default is \code{"plot"}.
#' @param output_dir Directory passed to the positional data
#'   preprocessing function. Defaults to \code{tempdir()}.
#'   The plots themselves are drawn on the current graphics device.
#'
#' @return A numeric vector of bar midpoints returned by the final
#'   \code{barplot()} call. The function is primarily used for its
#'   side effect of drawing phenotype and mutation summary plots.
#'
#' @examples
#' phenof <- system.file(
#'   "extdata", "example_phenotypes.txt",
#'   package = "diffdriver"
#' )
#' mutf <- system.file(
#'   "extdata", "example_mutations.txt",
#'   package = "diffdriver"
#' )
#'
#' pheno <- read.table(phenof, header = TRUE)
#' mut <- read.table(mutf, header = TRUE)
#'
#' \dontrun{
#' # Download the annotation files and replace this with their directory.
#' annodir <- "/path/to/annodir9"
#'
#' plot_mut(
#'   gene_name = "PIK3CA",
#'   mut = mut,
#'   pheno = pheno,
#'   totalnttype = 9,
#'   anno_dir = annodir,
#'   output_dir = tempdir()
#' )
#' }
#' @export
plot_mut <- function(gene_name, mut, pheno, totalnttype =96, anno_dir = ".", output_prefix = "plot", output_dir = tempdir()){
  mycolorsori <- c("#FF3D2E","#2b8cbe","#fdae61","#41ab5d","pink","#8C2DA6","#a65628")

  afileinfo <- list(file = file.path(anno_dir, paste0("anno", totalnttype, "_nttypeXXX_annodata.txt")),
                    header = aheader,
                    coltype = acoltype,
                    totalntype = totalnttype)

  rdata <- prep_positional_data(gene_name, afileinfo, BMRreg = NULL, output_prefix = output_prefix, output_dir =  output_dir)
  fanno <-  rdata$fanno
  ri <- rdata$ri
  ri$ridx <- 1:dim(ri)[1]


  # add nmut info.
  nmutdt <- data.table::data.table(table(mut$SampleID))
  colnames(nmutdt) <- c("SampleID", "Nmut")
  cdata <- prep_pheno_mut_data(mut, pheno, add_dt = nmutdt)
  mut <-cdata$mut
  ci <- cdata$ci
  pheno <- cdata$pheno

  muti <- na.omit(ci[ri[mut, on = c("chrom"= "Chromosome", "start" = "Position",  "ref" = "Ref",  "alt"= "Alt")], on = "SampleID"])
  mutmtx <- Matrix::sparseMatrix(i = muti$ridx, j = muti$cidx, dims = c(max(ri$ridx), max(ci$cidx)))


  df <-t(cbind(pheno[[cdata$phename]], colSums(mutmtx), colSums(mutmtx[fanno$functypecode8>0,]), colSums(mutmtx[fanno$mycons>0,]), pheno$Nmut))
  rownames(df) <- c("Phenotype", "Nonsyn", "LoF", "Cons.", "#Mut")
  df <- df[,order(df["#Mut",])]
  df <- df[,order(df["Phenotype",])]
  oldpar <- par(no.readonly = TRUE)
  on.exit(par(oldpar), add = TRUE)
  par(mfrow=c(dim(df)[1],1), mar=c(0.5,5,0.5,1))
  if (length(unique(df[1,]))==2) {
    # binary phenotype
    barplot(rep(1,length(df[1,])), col=c("white", "salmon")[as.factor(df[1,])], xaxt='n', yaxt = 'n', ylab= rownames(df)[1], border=NA)
  } else {
    barplot(df[1,], xaxt='n', yaxt = 'n', ylab= rownames(df)[1], border=NA)
  }
  for (i in 2:4){
    barplot(df[i,], col=mycolorsori[i], xaxt='n', yaxt = 'n', ylab= rownames(df)[i], border = mycolorsori[i])
  }
  barplot(df[5,], col=mycolorsori[5], xaxt='n', yaxt = 'n', ylim =c(0, quantile(df[5,], 0.99)[[1]]), ylab= rownames(df)[5], border=mycolorsori[5])
}
