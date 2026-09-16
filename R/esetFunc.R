#
# esetFunc.R
#
# Functions that extract information from ExpressionSet datasets
#################################################################

# Remove leading and trailing whitespace from a string.
trim <- function (x) gsub("^\\s+|\\s+$", "", x)

# If a factor has NA values, add an explicit "NA" level, so missing data is
# not silently dropped by functions that don't have an na.rm-style option.
addNullLevel <- function (x, ifany = FALSE) {
  return(factor(as.character(x),exclude=NULL))
}

#' Get the sample (subject) names of an ExpressionSet.
#' @param eset An \code{ExpressionSet}, or \code{NULL}.
#' @return Character vector of sample names, or \code{NULL} if \code{eset} is \code{NULL}.
#' @importFrom Biobase sampleNames pData varLabels featureNames experimentData
#' @importFrom Biobase expinfo pubMedIds abstract exprs annotation
#' @importFrom Biobase "exprs<-" "pData<-" "annotation<-"
#' @importFrom stats model.matrix p.adjust median sd quantile prcomp
#' @importFrom stats dnorm dlnorm pnorm plnorm rchisq rnorm density approxfun
#' @importFrom stats fivenum heatmap
#' @importFrom graphics par boxplot text axis rect image lines plot points
#' @importFrom graphics abline hist
#' @importFrom grDevices heat.colors
#' @export
getSamples <- function(eset) {
  if (is.null(eset))
    return(NULL)
  sampleNames(eset)
}

#' Get the factor-type phenotype variables of an ExpressionSet.
#'
#' Excludes factors which have all-unique levels or just one level.
#' @param eset An \code{ExpressionSet}.
#' @return Character vector of variable names, or \code{NULL} if \code{eset} is
#'   not an \code{ExpressionSet}.
#' @export
getFactors <- function(eset) {
  if ((is.null(eset)) || (class(eset) != "ExpressionSet"))
    return(NULL)
  fctrs <- intersect(which(sapply(pData(eset), class) == "factor"),
                   intersect(
                     which(sapply(pData(eset),
                                  nlevels) < dim(pData(eset))[1]),
                     which(sapply(pData(eset), nlevels) > 1)))
  varLabels(eset)[fctrs]
}

#' Get the numeric phenotype variables of an ExpressionSet.
#' @param eset An \code{ExpressionSet}.
#' @return Character vector of variable names, or \code{NULL} if \code{eset} is
#'   not an \code{ExpressionSet}.
#' @export
getNumeric <- function(eset) {
  if ((is.null(eset)) || (class(eset) != "ExpressionSet"))
    return(NULL)
  varLabels(eset)[which(sapply(pData(eset), class) %in%
                            c("integer","numeric"))]
}

#' Get all phenotype variables (factor and numeric) of an ExpressionSet.
#' @param eset An \code{ExpressionSet}.
#' @return Character vector of variable names.
#' @export
getVars <- function(eset) {
  if ((is.null(eset)) || (class(eset) != "ExpressionSet"))
    return(NULL)
  union(getNumeric(eset), getFactors(eset))
  #varLabels(eset)
}

#' Get the levels of a factor variable in an ExpressionSet's phenotype data.
#' @param eset An \code{ExpressionSet}.
#' @param factor Name of the factor variable.
#' @return Character vector of levels (including \code{"NA"} if the factor has
#'   missing values), or \code{NULL}.
#' @export
getLevels <- function(eset, factor) {
  if ((is.null(eset)) || (class(eset) != "ExpressionSet") ||
      (is.null(factor)))
    return(NULL)
  col <- which(colnames(pData(eset)) == factor)
  lvls <- NULL
  if (length(col) > 0) {
    tmp <- addNullLevel(pData(eset)[[col]], ifany=TRUE)
    lvls <- levels(tmp)
  }
  return(lvls)
}

#' Get metadata and summary statistics for an ExpressionSet.
#' @param eset An \code{ExpressionSet}.
#' @return A one-row data frame with experiment metadata (name, lab, contact,
#'   title, url, pubMedIds), sample/feature counts, and abstract, or \code{NULL}.
#' @export
esetInfo <- function(eset) {
  if ((is.null(eset)) || (class(eset) != "ExpressionSet"))
    return(NULL)
  expData <- experimentData(eset)
  data.frame(name=ifelse(nchar(expinfo(expData)["name"]) > 0,
                         expinfo(expData)["name"], "N/A"),
             lab=ifelse(nchar(expinfo(expData)["lab"]) > 0,
                        expinfo(expData)["lab"], "N/A"),
             contact=ifelse(nchar(expinfo(expData)["contact"]) > 0,
                            expinfo(expData)["contact"], "N/A"),
             title=ifelse(nchar(expinfo(expData)["title"]) > 0,
                          expinfo(expData)["title"], "N/A"),
             url=ifelse(nchar(expinfo(expData)["url"]) > 0,
                        expinfo(expData)["url"], "N/A"),
             pubMedIds=ifelse(nchar(pubMedIds(expData)) > 0,
                              pubMedIds(expData), "N/A"),
             samples=length(getSamples(eset)),
             features=length(featureNames(eset)),
             abstract=ifelse(nchar(abstract(expData)) > 0,
                             abstract(expData), "N/A"),
             row.names = NULL)
}

#' Summarize the factor-type phenotype variables of an ExpressionSet.
#' @param eset An \code{ExpressionSet}.
#' @return A data frame with one row per factor variable: the (truncated)
#'   variable name and a string of "level (count)" pairs, or \code{NULL} if
#'   there are no factor variables.
#' @export
getPhenoSummaryFactors <- function(eset) {
  fs <- getFactors(eset)
  if (length(fs) == 0)
    return(NULL)
  vs <- rep("", length(fs))
  for (i in 1:length(fs)) {
    f <- fs[i]
    tmp <- data.frame(table(pData(eset)[f]))
    vs[i] <- paste(sprintf("%s (%d)",tmp[,1], tmp[,2]), collapse=", ")
  }
  ldots <- rep("",length(fs))
  ldots[which(nchar(fs) > 20)] <- "..."
  data.frame(paste(substr(fs,1,20),ldots,sep = ""), vs)
}

#' Find rows with any missing (NA) values.
#'
#' Vectorized (\code{rowSums(is.na(E)) > 0}) rather than
#' \code{apply(E,1,anyNA)}: same result, but avoids one R-level function call
#' per row, which matters once \code{E} has tens of thousands of rows (genes).
#' @param E A numeric matrix.
#' @return Integer vector of row indices containing at least one \code{NA}.
findNAs <- function(E) {
  which(rowSums(is.na(E)) > 0)
}

#' Remove rows with missing (NA) values from a matrix.
#' @param E A numeric matrix.
#' @param impute If \code{TRUE}, rows with \code{NA} are kept as-is instead of
#'   removed (default \code{FALSE}).
#' @return The matrix with rows containing \code{NA} removed (unless
#'   \code{impute=TRUE}).
rmNAs <- function(E, impute=FALSE) {
  rowNA <- findNAs(E)
  if (!impute & (length(rowNA) > 0)) {
    E1 <- E[-rowNA,]
  } else {
    E1 <- E
  }
  E1
}

#' Summary statistics (five-number summary, mean, missing count) for a matrix.
#' @param E A numeric matrix.
#' @return Character vector: min, Q1, median, Q3, max, mean, number of \code{NA}s.
exprsSumm <- function(E) {
  nas <- length(which(is.na(E)))
  E1 <- rmNAs(E)
  ndig <- ceiling(log10(max(E1))) +1
  c(format(fivenum(E1),digits=ndig), format(mean(E1),digits=ndig),
    format(nas, digits=ndig))
}

#' Summarize the numeric phenotype variables of an ExpressionSet.
#' @param eset An \code{ExpressionSet}.
#' @return A data frame with one row per numeric variable (min, Q1, median,
#'   Q3, max, mean, missing count), or \code{NULL} if there are no numeric
#'   variables.
#' @export
getPhenoSummaryNumeric <- function(eset) {
  ns <- getNumeric(eset)
  if (length(ns) == 0)
    return(NULL)
  vs <- matrix(0, nrow=length(ns), ncol=7)
  for (i in 1:length(ns)) {
    n <- ns[i]
    vs[i,] <- exprsSumm(as.matrix(pData(eset)[n]))
  }
  rownames(vs) <- ns
  colnames(vs) <- c("min","Q1","Median","Q3", "max", "Mean", "Missing")
  data.frame(vs)
}
