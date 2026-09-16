#
# analysis.R
#
# Model fitting orchestration: build the design/data for a two-group
# comparison, run the selected model, and store the result in the dvxdat
# session list (analogous to the "Analyze" tab of the old Shiny app).
#################################################################

#' Build the expression matrix and design matrix for a two-group comparison.
#' @param eset An \code{ExpressionSet}.
#' @param factorDiffMean Name of the phenotype factor defining the two groups.
#' @param refLevel Character vector of level(s) of \code{factorDiffMean} that
#'   make up the baseline (reference) group.
#' @param trtLevel Character vector of level(s) of \code{factorDiffMean} that
#'   make up the treatment group.
#' @param predictors Character vector of additional phenotype variables to
#'   include as predictors in the design matrix (default none).
#' @return A list with \code{design} (the design matrix), \code{y} (the
#'   expression matrix restricted to the two groups), \code{baseline} and
#'   \code{trtmnt} (the level labels passed in).
#' @export
dataForAnalysis <- function(eset, factorDiffMean, refLevel, trtLevel,
                             predictors = character(0)) {
  M <- rmNAs(exprs(eset))
  pheno <- pData(eset)
  col <- which(colnames(pheno) == factorDiffMean)
  grp0 <- rownames(pheno)[which(pheno[[col]] %in% refLevel)]
  grp1 <- rownames(pheno)[which(pheno[[col]] %in% trtLevel)]
  y <- M[,c(grp0,grp1)]
  ph <- pheno[c(grp0,grp1),]
  design <- cbind(Grp1=1,Grp2vs1=c(rep(0,length(grp0)),rep(1,length(grp1))))
  if (length(predictors) > 0) {
    design <- cbind(design, ph[,predictors])
    colnames(design) [-(1:2)] <- predictors
  }
  list(design = design, y = y,
       baseline = refLevel, trtmnt = trtLevel)
}

#' Calculate raw per-gene differential dispersion and expression statistics.
#'
#' Computes, for each gene, the log-ratio of the two groups' variances
#' (bias-corrected against their chi-squared null) and a moderated mean
#' difference from \code{limma::lmFit()}. These are the raw statistics that
#' \code{runModel()} then fits a mixture model to.
#'
#' Genes with zero variance within either group (an undefined log-variance,
#' \code{-Inf}) are dropped from \emph{every} returned vector — \code{ux},
#' \code{vx}, and \code{mx} alike — so they stay the same length and
#' index-aligned with each other and with \code{exc}. (\code{mx} in
#' particular must be filtered explicitly here, since it comes from
#' \code{lmFit()} on the full, unfiltered gene set.)
#' @param lmdata A list as returned by \code{dataForAnalysis()}.
#' @return A list with \code{exc} (indices of the excluded genes, into the
#'   original full gene set), \code{d0}/\code{d1} (group degrees of freedom,
#'   scalars), and \code{ux}/\code{vx}/\code{mx} (summed log-variances,
#'   log-variance ratio, and moderated mean difference — each of length
#'   \code{nrow(lmdata$y) - length(exc)}, in the same gene order with the
#'   \code{exc} genes removed).
#' @importFrom limma lmFit eBayes
#' @export
VarMeanStatistics <- function(lmdata) {
  rtn <- sapply(c("exc","d0","d1","us","vx","mx"),function(x) NULL)
  grp0 <- which(lmdata$design[,"Grp2vs1"] == 0)
  grp1 <- which(lmdata$design[,"Grp2vs1"] == 1)
  d0 <- length(grp0) - 1
  d1 <- length(grp1) - 1
  G <- dim(lmdata$y)[1]
  if (min(d0,d1) <= 0)
    return(NULL)
  set.seed(113577)
  vars0 <- log(apply(lmdata$y[,grp0],1,"var")) - log(rchisq(G,d0)/d0)
  set.seed(773511)
  vars1 <- log(apply(lmdata$y[,grp1],1,"var")) - log(rchisq(G,d1)/d1)
  exc <- union(which(vars0 == -Inf), which(vars1 == -Inf))
  if(length(exc) > 0) {
    vars0 <- vars0[-exc]
    vars1 <- vars1[-exc]
  }
  rtn$exc <- exc
  rtn$d0  <- d0
  rtn$d1  <- d1
  rtn$ux <- vars1 + vars0
  rtn$vx <- vars1 - vars0
  mm <- model.matrix(~., data=as.data.frame(lmdata$design))
  lmfit <- lmFit(lmdata$y, mm[,-1])
  mx <- lmfit$coefficients[,2]
  ## `mx` must be excluded the same way as vars0/vars1 above, or it ends up
  ## one length per excluded gene longer than ux/vx -- silently misaligning
  ## (via recycling) or crashing runModel()'s downstream arithmetic whenever
  ## any gene has zero variance within a compared group (common in real
  ## expression data; never happens with continuous random-noise test data).
  if (length(exc) > 0)
    mx <- mx[-exc]
  rtn$mx <- mx
  return(rtn)
}

#' Run a differential variation/expression model and store it in \code{dvxdat}.
#'
#' Builds the two-group data via \code{dataForAnalysis()}, fits the selected
#' model (\code{"L2N"}/\code{"N3"} mixture via \code{runModel()}, or
#' \code{"limma"}), and appends the result to \code{dvxdat$analyses}. If an
#' analysis with the same factor/levels/predictors/model \emph{and} the same
#' \code{dvxdat$ftParams} already exists, it is reused instead of being
#' re-fit (matching the old Shiny app's behavior, extended to also compare
#' filter/transform settings so a stale fit from before a later re-filter is
#' never silently reused).
#'
#' Errors with a clear message (rather than crashing inside \code{var()}/
#' \code{apply()}) if either compared group has fewer than 2 samples, since
#' within-group variance is undefined for a single sample.
#' @param eset An \code{ExpressionSet}.
#' @param factorDiffMean Name of the phenotype factor defining the two groups.
#' @param refLevel Character vector of baseline level(s).
#' @param trtLevel Character vector of treatment level(s).
#' @param predictors Character vector of additional predictors (default none).
#' @param fittedModel One of \code{"L2N"}, \code{"N3"}, \code{"limma"}.
#' @param trimpct Trim percentile used later for plotting fitted histograms;
#'   stored in \code{dvxdat$trimpct} (default 0.001).
#' @param name Optional analysis name; if \code{NULL}, an auto-incrementing
#'   \code{"Analysis N"} name is generated.
#' @return The (possibly de-duplicated) analysis name, invisibly stored as
#'   \code{dvxdat$currentAnalysis}.
#' @export
runAnalysis <- function(eset, factorDiffMean, refLevel, trtLevel,
                         predictors = character(0),
                         fittedModel = c("L2N", "N3", "limma"),
                         trimpct = 0.001, name = NULL) {
  fittedModel <- match.arg(fittedModel)
  if (is.null(dvxdat$analyses))
    dvxdat$analyses <<- list()
  dvxdat$trimpct <<- trimpct

  if (is.null(name) || !nzchar(name)) {
    Nanalyses <- length(dvxdat$analyses) + 1
    name <- paste("Analysis", Nanalyses)
    while (name %in% names(dvxdat$analyses)) {
      Nanalyses <- Nanalyses + 1
      name <- paste("Analysis", Nanalyses)
    }
  }

  newAnalysis <- list(factorDiffMean = factorDiffMean, mixModel = fittedModel,
                       refLevel = refLevel, trtLevel = trtLevel,
                       predictors = predictors, name = name,
                       dataset = dvxdat$dataFile, ftParams = dvxdat$ftParams)

  ## Reuse a previously-run analysis with the same specification, rather
  ## than re-fitting (fitting the mixture models can be slow). `ftParams` is
  ## included in the comparison so that re-running the same factor/levels
  ## after changing the filter/transform settings does NOT return a stale
  ## fit from before the data changed.
  omit <- c("name", "x", "genenames", "gofM", "gofV")
  for (analysis in dvxdat$analyses) {
    if (isTRUE(all.equal(newAnalysis[!names(newAnalysis) %in% omit],
                          analysis[!names(analysis) %in% omit]))) {
      dvxdat$currentAnalysis <<- analysis$name
      return(invisible(analysis$name))
    }
  }

  lmdata <- dataForAnalysis(eset, factorDiffMean, refLevel, trtLevel, predictors)
  n0 <- sum(lmdata$design[, "Grp2vs1"] == 0)
  n1 <- sum(lmdata$design[, "Grp2vs1"] == 1)
  if (n0 < 2 || n1 < 2)
    stop(sprintf(
      "Each group needs at least 2 samples to fit a model (baseline: %d, treatment: %d).",
      n0, n1))
  if (fittedModel %in% c("L2N", "N3")) {
    newAnalysis$x <- runModel(lmdata, mixturemodel = fittedModel)
    newAnalysis$gofM <- GoodnessOfFit(newAnalysis$x$fittedMean, mixturemodel = fittedModel)
    newAnalysis$gofV <- GoodnessOfFit(newAnalysis$x$fittedVar, mixturemodel = fittedModel)
  } else { # limma
    mm <- model.matrix(~., data = as.data.frame(lmdata$design))
    newAnalysis$x <- eBayes(lmFit(lmdata$y, mm[, -1]))
    p0L <- 1 - newAnalysis$x$proportion
    newAnalysis$gofM <- GoodnessOfFitLimma(
      newAnalysis$x$coefficients[, 2],
      sd0 = sqrt(1/n0 + 1/n1) * sqrt(median(newAnalysis$x$s2.post)),
      sd1 = sqrt(1/n0 + 1/n1 + newAnalysis$x$s2.prior) * sqrt(median(newAnalysis$x$s2.post)),
      p0L)
  }
  newAnalysis$genenames <- featureNames(eset)

  dvxdat$analyses[[name]] <<- newAnalysis
  dvxdat$currentAnalysis <<- name
  invisible(name)
}
