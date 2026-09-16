#
# io.R
#
# Loading, filtering/transforming, and saving ExpressionSet data sets.
# Replaces the Shiny file-upload/DataF()/save-reactive plumbing in the old
# server.R with plain functions operating on the dvxdat session list.
#################################################################

#' Path of the saved-session file for a given data file.
#'
#' A sibling file named after the data file (e.g. \verb{myData.DVXSession.RData}
#' next to \verb{myData.RData}), rather than one generic
#' \verb{DVXSession.RData} per folder. Using a per-file name (instead of
#' RCMap's per-folder convention, which fits RCMap's one-project-per-folder
#' model) avoids silently resuming the wrong session when a folder holds more
#' than one data set.
#' @param dataFile Path to the \code{.RData} data file.
#' @return The path of the associated session file (which may or may not exist).
sessionFilePath <- function(dataFile) {
  file.path(dirname(dataFile),
            paste0(tools::file_path_sans_ext(basename(dataFile)), ".DVXSession.RData"))
}

#' Interactively choose and load an ExpressionSet \code{.RData} file.
#'
#' Prompts the user (via \code{choose_file()}) to pick a \code{.RData} file
#' containing a single \code{ExpressionSet} object, and initializes
#' \code{dvxdat} from it. If a previous session was saved for this exact data
#' file (see \code{sessionFilePath()}), offers to resume it instead of
#' reloading from scratch (mirroring \code{RCMap::initCMap()}'s session-resume
#' prompt).
#' @return The (invisibly returned) \code{dvxdat} list, or \code{NULL} if the
#'   user canceled the file chooser.
#' @export
loadDVXData <- function() {
  path <- choose_file()
  if (is.null(path) || !nzchar(path))
    return(invisible(NULL))

  sessionFile <- sessionFilePath(path)
  if (file.exists(sessionFile)) {
    cat(sprintf("A previous DVX session was found for %s.\n", basename(path)))
    ans <- readline("Press Enter to resume it, or type L to load fresh from the data file: ")
    if (!identical(toupper(trimws(ans)), "L")) {
      e <- new.env()
      load(sessionFile, envir = e)
      dvxdat <<- e$dvxdat
      return(invisible(dvxdat))
    }
  }

  esetRaw <- get(load(path))
  if (!inherits(esetRaw, "ExpressionSet"))
    stop("The selected file does not contain an ExpressionSet object.")

  dvxdat <<- list(
    dataFile = path,
    esetRaw = esetRaw,
    eset = esetRaw,
    ftParams = list(subjectFilter = "Any", factorFilter = "None",
                     exprsFilterFun = "none", exprsFilterOp = "",
                     filterthreshold = 0, exprsXform = "identity",
                     chooseXformParam = 0, centerAll = FALSE),
    trimpct = 0.001,
    analyses = list(),
    currentAnalysis = NULL,
    reportPlots = list(),
    reportAnalyses = character(0)
  )
  invisible(dvxdat)
}

#' Apply filter/transform settings to the raw \code{ExpressionSet}.
#'
#' Re-applies \code{ftParams} to \code{esetRaw} from scratch (not to the
#' already-filtered working copy), so re-applying after changing a setting
#' does not compound with a previous filter/transform pass. Excludes subjects
#' with no data (or missing the chosen filter variable), then excludes
#' features failing the expression filter, then removes any remaining rows
#' with \code{NA}, then applies the chosen transform and optional median
#' centering.
#' @param esetRaw The originally loaded, unfiltered \code{ExpressionSet}.
#' @param ftParams A list with elements \code{subjectFilter},
#'   \code{exprsFilterFun}, \code{exprsFilterOp}, \code{filterthreshold},
#'   \code{exprsXform}, \code{chooseXformParam}, \code{centerAll}.
#' @return The filtered/transformed \code{ExpressionSet}.
#' @export
applyFilterTransform <- function(esetRaw, ftParams) {
  df <- esetRaw
  eset <- exprs(df)
  ## is.na() is already vectorized over the whole matrix; the apply() this
  ## replaced was calling it once per column for no benefit.
  excsubj <- which(colSums(is.na(eset)) == nrow(eset))
  if (length(excsubj) > 0) {
    cat("Removing", length(excsubj), "subjects with no expression data\n")
  }
  if (length(ftParams$subjectFilter) > 0) {
    if (ftParams$subjectFilter == "Any") {
      excsubj <- union(excsubj, which(apply(is.na(pData(df)),1,max) == 1))
    } else {
      col <- which(colnames(pData(df)) == ftParams$subjectFilter)
      excsubj <- union(excsubj, which(is.na(pData(df)[,col])))
    }
  }

  if (length(excsubj) > 0) {
    df <- df[,-excsubj]
  }
  if ((ftParams$exprsFilterFun != "none") && (ftParams$exprsFilterOp != "")) {
    exc <- parse(text=sprintf("which(apply(exprs(df),1,%s) %s %f)",
                              ftParams$exprsFilterFun,ftParams$exprsFilterOp,
                              as.numeric(ftParams$filterthreshold)))
    exc <- eval(exc)
    if (length(exc) > 0) {
      df <- df[-exc]
    }
  }

  E <- rmNAs(exprs(df))
  rowNA <- findNAs(exprs(df))
  if (length(rowNA) > 0) {
    df <- df[-rowNA,]
  }
  G <- nrow(E)
  ones <- rep(1,G)
  if (length(ftParams$exprsXform) > 0) {
    if (ftParams$exprsXform == "log2(c+x)") {
      cprm <- as.numeric(ftParams$chooseXformParam)
      if (cprm + min(E) <= 0)
        cprm = -min(E)+1
      E <- log2(E+cprm)
    }
    if (ftParams$exprsXform == "Gaussian noise(0,c=sd)") {
      sdv <- as.numeric(ftParams$chooseXformParam)
      if (sdv <= 0) {
        sdv <- 1e-3
      }
      E <- E+rnorm(G,0,sdv)
    }
  }
  if (isTRUE(ftParams$centerAll)) {
    meds <- apply(E,2,median)
    meds <- meds - meds[1]
    E <- E - ones%o%meds
  }
  exprs(df) <- E
  return(df)
}

#' Save a (possibly subsetted) \code{ExpressionSet} to a \code{.RData} file.
#'
#' Restricts the data set to the chosen subjects and phenotype variables,
#' drops unused factor levels, sets the annotation/description, and writes it
#' out. Also updates \code{dvxdat$dataFile}/\code{esetRaw}/\code{eset} to the
#' saved data set, matching the old Shiny app's behavior of switching the
#' active data set to what was just saved.
#' @param eset The \code{ExpressionSet} to save (typically \code{dvxdat$eset}).
#' @param fileName Output \code{.RData} path.
#' @param variables Character vector of phenotype variables to keep.
#' @param samples Character vector of subject/sample names to keep.
#' @param description Optional annotation/description text (default \code{""}).
#' @return The \code{fileName}, invisibly.
#' @export
saveDataset <- function(eset, fileName, variables, samples, description = "") {
  if (length(variables) == 0 || length(samples) == 0)
    stop("At least one variable and one subject must be selected.")
  ## Subset samples via ExpressionSet's own `[` first, so exprs() and
  ## pData() are resized together and the object stays valid at every step
  ## (assigning a narrower exprs() while pData() still has the old row count
  ## fails ExpressionSet's validity check).
  keepsamples <- which(colnames(exprs(eset)) %in% samples)
  df <- eset[, keepsamples]
  pdcols <- colnames(pData(df))
  keepvariables <- which(pdcols %in% variables)
  newPd <- data.frame(pData(df)[, keepvariables, drop = FALSE])
  rownames(newPd) <- rownames(pData(df))
  colnames(newPd) <- pdcols[keepvariables]
  for (col in seq_len(ncol(newPd))) {
    if (is.factor(newPd[,col]))
      newPd[,col] <- droplevels(newPd[,col])
  }
  pData(df) <- newPd
  annotation(df) <- description
  save(df, file = fileName)

  dvxdat$dataFile <<- fileName
  dvxdat$esetRaw <<- df
  dvxdat$eset <<- df
  invisible(fileName)
}
