
prep_positional_data <- function(gene, afileinfo, BMRreg = NULL, output_prefix = NULL, output_dir = tempdir()){
  gene <- data.frame(gene)
  fixmusdfile <- system.file("extdata", "colmu_sd_funct78.Rdata", package = "diffdriver")
  genef <- tempfile(output_prefix, tmpdir = output_dir )
  write.table(gene, file = genef, col.names = F, quote = F, row.names = F)
  matrixlist <- readmodeldata(afileinfo, yfileinfo = NULL, c(bmvars,funcvars), funcvmuttype, readinvars , qnvars, functypecodelevel, qnvarimpute=c(-1.8), cvarimpute = 0, genesubset=genef, fixmusd= fixmusdfile)
  chrposmatrixlist <- ddmread(afileinfo, yfileinfo = NULL, c("chrom", "start","ref","alt","nttypecode"), funcvmuttype, c("genename", "chrom", "start", "ref", "alt", "functypecode", "ssp", "nttypecode"), genesubset=genef)
  file.remove(genef)

  # ------ debug------------------
  # save(matrixlist, chrposmatrixlist, file = '/dartfs-hpc/rc/home/m/f0052zm/temp/output/debug_glmdt_96_sig.Rd')
  # load('/dartfs-hpc/rc/home/m/f0052zm/temp/output/debug_glmdt_96_sig.Rd')
  totalnttype <- length(matrixlist)
  for (t in 1:  totalnttype){
    b1 <- which(sapply(matrixlist[[t]][[3]], grepl, pattern="[;,|]"))
    matrixlist[[t]][[3]][b1,] <- unlist(lapply(sapply(matrixlist[[t]][[3]][b1,], strsplit, split="[;,|]"), function(x) intersect(x,gene[,1])[1]))
    b2 <- which(sapply(chrposmatrixlist[[t]][[3]], grepl, pattern="[;,|]"))
    chrposmatrixlist[[t]][[3]][b2,] <- unlist(lapply(sapply(matrixlist[[t]][[3]][b2,], strsplit, split="[;,|]"), function(x) intersect(x,gene[,1])[1]))
  }

  matrixlisttemp <- copy(matrixlist)
  chrposmatrixlisttemp <- copy(chrposmatrixlist)
  y_g_s <- BMRreg$Y_g_s_all[gene][,1:2, with=F]
  y_g_s[is.na(y_g_s)] <- 0
  mu_g_s <- BMRreg$Mu_g_s_all[gene][,1:2, with=F]
  mu_g_s[is.na(mu_g_s)] <- 0

  glmdtall <- matrixlistToGLM(matrixlisttemp, chrposmatrixlisttemp, BMRreg$BMRpars, mu_g_s, y_g_s, fixpars=NULL)
  rm(matrixlisttemp,chrposmatrixlisttemp,matrixlist,chrposmatrixlist); gc()

  # ------ debug -------------------
  # save(glmdtall, file = '/dartfs-hpc/rc/home/m/f0052zm/temp/output/debug_glmdt_96_sig.Rd')

  # functional annotation (fanno) :data.table, each row has functional annotation for each possible mutation
  fanno <- glmdtall[[1]]

  # row index (ri): chr pos ref alt
  ri <- glmdtall[[2]][,.(chrom,genename,start,ref,alt,nttypecode)]

  return(list("fanno" = fanno,
              "ri"  = ri,
              "BMRbaseline" = glmdtall[[1]]$baseline))

}


# mutations (mut): data.table, with columns Chromosome, Position, Ref, Alt, SampleID
# covariates: optional. Either a path to a file or a data frame. Must contain a
#   `SampleID` column plus one or more covariate columns (numeric or categorical).
prep_pheno_mut_data <- function(mut, pheno, covariates = NULL, add_dt = NULL){
  mut <- data.table::data.table(mut)
  if (!grepl('chr', mut$Chromosome[1], fixed = T)) {mut$Chromosome <- paste0("chr",mut$Chromosome)}

  # sample annotation (pheno):data.table, with columns BMR label, No. syn and phenotype.
  pheno <- data.table::data.table(pheno)
  pheno <- pheno[, 1:2]
  message("Only keeping the first two columns of the phenotype data frame.")


  colnames(pheno)[2] <- gsub(" ", "_", colnames(pheno)[2])
  phename= colnames(pheno)[2]
  message(paste0("phenotype name is ", phename ))

  # covariates (optional): read from file or data frame, keep complete cases only.
  if (!is.null(covariates)){
    if (is.character(covariates) && length(covariates) == 1){
      covariates <- data.table::fread(covariates)
    } else {
      covariates <- data.table::data.table(covariates)
    }
    if (!("SampleID" %in% colnames(covariates))){
      stop("covariates must contain a 'SampleID' column.")
    }
    covcols <- setdiff(colnames(covariates), "SampleID")
    if (length(covcols) == 0){
      stop("covariates must contain at least one covariate column besides SampleID.")
    }
    # keep only samples with complete covariate information.
    covariates <- covariates[stats::complete.cases(covariates[, covcols, with = FALSE]), ]
  }

  shared=intersect(mut$SampleID,pheno$SampleID)
  if (!is.null(covariates)){
    # only keep samples that also have covariate information.
    shared <- intersect(shared, covariates$SampleID)
  }
  if (length(shared) < 10){
    stop("too few samples with both phenotype and mutation data.")
  }
  index1=which(pheno$SampleID %in% shared)
  index2=which(mut$SampleID %in% shared)

  pheno = pheno[index1,]
  mut<- mut[index2,]
  if (!is.null(covariates)){
    covariates <- covariates[covariates$SampleID %in% shared, ]
  }

  # column index (ci): sampleID
  ci <- pheno[,"SampleID"]
  ci[,"cidx" := 1:dim(pheno)[1]]

  if (!is.null(add_dt)){
    # add nsyn info.
    pheno <- merge(pheno, add_dt)
    pheno <- pheno[match(ci$SampleID, pheno$SampleID),]
  }

  # build covariate design matrix aligned to ci (sample) order. Categorical
  # columns are expanded into dummy variables; numeric columns are kept as-is.
  cov <- NULL
  if (!is.null(covariates)){
    covariates <- covariates[match(ci$SampleID, covariates$SampleID), ]
    covcols <- setdiff(colnames(covariates), "SampleID")
    covdf <- as.data.frame(covariates[, covcols, with = FALSE])

    # Warn about (and drop) covariates that are single-level / have no variance
    # among the retained samples: they carry no information and would make the
    # model rank-deficient (a single-level categorical covariate would also error
    # in model.matrix).
    nlevels_cov <- vapply(covdf, function(x) length(unique(x[!is.na(x)])), integer(1))
    const_cov <- names(nlevels_cov)[nlevels_cov < 2]
    if (length(const_cov) > 0){
      warning(sprintf("Covariate(s) with a single level (no variance) among the %d retained samples were dropped: %s",
                      nrow(covdf), paste(const_cov, collapse = ", ")))
      covdf <- covdf[, setdiff(names(covdf), const_cov), drop = FALSE]
    }

    if (ncol(covdf) == 0){
      warning("No covariates with variance remain; proceeding without covariate adjustment.")
      cov <- NULL
    } else {
      char_cols <- vapply(covdf, is.character, logical(1))
      covdf[char_cols] <- lapply(covdf[char_cols], factor)
      cov <- stats::model.matrix(~ ., data = covdf)[, -1, drop = FALSE] # drop intercept
      print(paste0("number of covariate terms added to the model: ", ncol(cov)))
      print(paste0("covariate terms: ", paste(colnames(cov), collapse = ", ")))
    }
  }

  message(paste0("number of samples shared in phenotype and mutation file: ", dim(pheno)[1]))

  return(list("pheno" = pheno,
              "mut"   = mut,
              "ci"    = ci,
              "phename" = phename,
              "cov" = cov))
}





