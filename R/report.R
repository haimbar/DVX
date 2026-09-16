#
# report.R
#
# Markdown report generation, and bookkeeping for which plots/analyses are
# flagged for inclusion in the report. Replaces the old Shiny app's RTF
# saveReport() (helper.R) and its "include in report" checkbox plumbing.
#################################################################

## ---- report-flag bookkeeping (dvxdat$reportPlots) -------------------------

#' Check whether a plot is already flagged for the report.
#'
#' @param plotType One of \code{dvxPlotChoices()}, or \code{NULL}.
#' @param plotInfo The parameter vector for that plot, as returned by
#'   \code{gatherPlotParams()}.
#' @param reportPlots \code{dvxdat$reportPlots}: a list keyed by plot type,
#'   each element a list of previously-flagged parameter vectors.
#' @return The 1-based index of the match within
#'   \code{reportPlots[[plotType]]}, or \code{NULL} if not flagged (or if
#'   \code{plotType} is \code{NULL}).
checkResultSaved <- function(plotType, plotInfo, reportPlots) {
  saved <- NULL
  if (is.null(plotType))
    return(saved)
  if (!is.null(reportPlots[[plotType]])) {
    n <- length(reportPlots[[plotType]])
    for (i in seq_len(n)) {
      if (all(plotInfo == reportPlots[[plotType]][[i]])) {
        saved <- i
        break
      }
    }
  }
  saved
}

#' Flag a plot for inclusion in the report.
#'
#' A pure function: does not touch \code{dvxdat} itself, so the caller is
#' responsible for \code{dvxdat$reportPlots <<- saveResult(...)}. A no-op if
#' the same (type, parameters) combination is already flagged.
#' @param plotType One of \code{dvxPlotChoices()}.
#' @param plotInfo The parameter vector for that plot, as returned by
#'   \code{gatherPlotParams()}.
#' @param reportPlots \code{dvxdat$reportPlots}.
#' @return The updated \code{reportPlots} list.
saveResult <- function(plotType, plotInfo, reportPlots) {
  if (is.null(reportPlots[[plotType]])) {
    reportPlots[[plotType]] <- list(plotInfo)
  } else {
    saved <- checkResultSaved(plotType, plotInfo, reportPlots)
    if (is.null(saved)) {
      n <- length(reportPlots[[plotType]])
      reportPlots[[plotType]][[n + 1]] <- plotInfo
    }
  }
  reportPlots
}

#' Un-flag a previously-flagged plot.
#'
#' A pure function; see \code{saveResult()}. Drops the \code{plotType} key
#' entirely once its last flagged item is removed.
#' @param plotType One of \code{dvxPlotChoices()}.
#' @param plotInfo The parameter vector for that plot, as returned by
#'   \code{gatherPlotParams()}.
#' @param reportPlots \code{dvxdat$reportPlots}.
#' @return The updated \code{reportPlots} list.
removeResult <- function(plotType, plotInfo, reportPlots) {
  if (!is.null(reportPlots[[plotType]])) {
    saved <- checkResultSaved(plotType, plotInfo, reportPlots)
    if (!is.null(saved)) {
      reportPlots[[plotType]][[saved]] <- NULL
      if (length(reportPlots[[plotType]]) == 0)
        reportPlots[[plotType]] <- NULL
    }
  }
  reportPlots
}

## ---- Markdown helpers ------------------------------------------------------

#' Render a data frame as a GitHub-flavored Markdown table.
#'
#' All cells are coerced to character; pipe characters and embedded newlines
#' are escaped/collapsed so they can't break the table's row structure.
#' @param df A data frame (any column types; all are converted with
#'   \code{as.character()}).
#' @return A single string: the Markdown table (header, separator, and rows,
#'   newline-joined).
df_to_md_table <- function(df) {
  esc <- function(x) gsub("\\|", "\\\\|", gsub("\n", " ", as.character(x)))
  df[] <- lapply(df, esc)
  hdr <- paste0("| ", paste(colnames(df), collapse = " | "), " |")
  sep <- paste0("|", paste(rep("---", ncol(df)), collapse = "|"), "|")
  rows <- apply(df, 1, function(r) paste0("| ", paste(r, collapse = " | "), " |"))
  paste(c(hdr, sep, rows), collapse = "\n")
}

#' Dispatch a plot-type/parameter combination to the matching \code{Plot*()} function.
#'
#' Used both to draw a plot interactively from the Plots menu, and (wrapped
#' in \code{png()}/\code{dev.off()}) to render a flagged plot into the
#' report's image files.
#' @param eset An \code{ExpressionSet}.
#' @param plotType One of \code{dvxPlotChoices()}.
#' @param plotItem The parameter vector for that plot, as returned by
#'   \code{gatherPlotParams()}.
#' @return Called for its side effect (a base graphics plot). Returns
#'   whatever the underlying \code{Plot*()} function returns (typically
#'   \code{NULL} invisibly).
renderReportPlot <- function(eset, plotType, plotItem) {
  switch(plotType,
         "Boxplot" = PlotBoxplot(eset, plotItem[1]),
         "Histogram" = PlotHistogram(eset, plotItem[1]),
         "Flat Histograms" = flatHist(exprs(eset)),
         "Principal Components" = PlotPC(eset, plotItem[1]),
         "Heat Map" = PlotHM(eset, plotItem[1]),
         "Means" = PlotMeans(eset, plotItem[1], plotItem[2], plotItem[3]),
         "Variances" = PlotVariances(eset, plotItem[1], plotItem[2], plotItem[3]),
         "Coefficients of Variation" = PlotCV(eset, plotItem[1], plotItem[2], plotItem[3]),
         "Mean vs. Variance" = PlotMV(eset, plotItem[1], plotItem[2]),
         "Bland Altman" = PlotBA(eset, plotItem[1], plotItem[2], plotItem[3])
  )
}

## ---- report generation -----------------------------------------------------

#' Build a Markdown report of the current data set, flagged plots, and analyses.
#'
#' Writes a self-contained Markdown file, with every plot flagged via the
#' Plots menu and every analysis flagged via the Results menu rendered to a
#' PNG image in a sibling \verb{<outFile>_files/} folder and embedded with
#' Markdown image syntax. Replaces the old Shiny app's RTF report.
#'
#' If a flagged item can no longer be rendered (e.g. it references a factor
#' level that no longer exists after a later filter/transform), that one item
#' is skipped with a note in its place in the report and a console warning;
#' the rest of the report is still generated rather than the whole call
#' erroring out with nothing written.
#' @param outFile Path to the \code{.md} file to write.
#' @return \code{outFile}, invisibly.
#' @importFrom grDevices png dev.off
#' @importFrom stats median
#' @export
buildReport <- function(outFile) {
  eset <- dvxdat$eset
  imgDir <- paste0(tools::file_path_sans_ext(outFile), "_files")
  dir.create(imgDir, showWarnings = FALSE, recursive = TRUE)
  imgRelDir <- basename(imgDir)

  lines <- character(0)
  add <- function(...) lines <<- c(lines, paste0(...))

  add("# DVX - Differential Variation and eXpression analysis")
  add("")
  add(format(Sys.time(), "*Report generated on %B %d, %Y at %H:%M:%S*"))
  add("")

  add("## ExpressionSet metadata")
  add("")
  info <- esetInfo(eset)
  add(df_to_md_table(data.frame(Field = colnames(info),
                                 Value = as.character(t(info)),
                                 stringsAsFactors = FALSE)))
  add("")

  add("## Gene expression statistics")
  add("")
  gs <- matrix(exprsSumm(exprs(eset)), byrow = TRUE, nrow = 1,
               dimnames = list(NULL, c("min","Q1","Median","Q3","max","Mean","Missing")))
  add(df_to_md_table(as.data.frame(gs)))
  add("")

  fSumm <- getPhenoSummaryFactors(eset)
  if (!is.null(fSumm)) {
    colnames(fSumm) <- c("Variable", "Content (counts)")
    add("## Phenotype data (factors)")
    add("")
    add(df_to_md_table(fSumm))
    add("")
  }

  nSumm <- getPhenoSummaryNumeric(eset)
  if (!is.null(nSumm)) {
    add("## Phenotype data (numeric)")
    add("")
    add(df_to_md_table(cbind(Variable = rownames(nSumm), nSumm)))
    add("")
  }

  if (length(dvxdat$reportPlots) > 0) {
    add("## Plots")
    add("")
    for (plotType in names(dvxdat$reportPlots)) {
      items <- dvxdat$reportPlots[[plotType]]
      for (i in seq_along(items)) {
        plotItem <- items[[i]]
        label <- if (is.logical(plotItem)) plotType else
          sprintf("%s (%s)", plotType, paste(plotItem, collapse = ", "))
        imgFile <- file.path(imgDir, sprintf("%s_%d.png",
                                              gsub("[^A-Za-z0-9]+", "_", plotType), i))
        renderErr <- NULL
        grDevices::png(imgFile, width = 1200, height = 1000, res = 150)
        tryCatch(renderReportPlot(eset, plotType, plotItem),
                 error = function(e) renderErr <<- conditionMessage(e),
                 finally = grDevices::dev.off())
        add(sprintf("### %s", label))
        add("")
        if (is.null(renderErr)) {
          add(sprintf("![%s](%s/%s)", plotType, imgRelDir, basename(imgFile)))
        } else {
          unlink(imgFile)
          add(sprintf("*Could not render this plot: %s*", renderErr))
          cat(yellow(sprintf("Skipped '%s' in report: %s\n", label, renderErr)))
        }
        add("")
      }
    }
  }

  if (length(dvxdat$reportAnalyses) > 0) {
    add("## Analyses")
    add("")
    for (analysisName in dvxdat$reportAnalyses) {
      analysis <- dvxdat$analyses[[analysisName]]
      if (is.null(analysis))
        next
      add(sprintf("### %s", analysisName))
      add("")
      add(sprintf("- **Dataset:** %s", analysis$dataset))
      add(sprintf("- **Differential factor:** %s", analysis$factorDiffMean))
      add(sprintf("- **Baseline level:** %s", paste(analysis$refLevel, collapse = ", ")))
      add(sprintf("- **Treatment level:** %s", paste(analysis$trtLevel, collapse = ", ")))
      add(sprintf("- **Model:** %s", analysis$mixModel))
      add(sprintf("- **Predictors:** %s", paste(analysis$predictors, collapse = ", ")))
      if (!is.null(analysis$annotation) && nzchar(analysis$annotation))
        add(sprintf("- **Annotation:** %s", analysis$annotation))
      add("")

      safeName <- gsub("[^A-Za-z0-9]+", "_", analysisName)
      fitImg <- file.path(imgDir, sprintf("%s_fit.png", safeName))
      pImg   <- file.path(imgDir, sprintf("%s_pvalues.png", safeName))

      if (analysis$mixModel %in% c("N3", "L2N")) {
        grDevices::png(fitImg, width = 1200, height = 1400, res = 150)
        tryCatch(plotVarMeanFit(analysis$x, analysis$gofM, analysis$gofV,
                                 trim = dvxdat$trimpct, mixturemodel = analysis$mixModel),
                 finally = grDevices::dev.off())
        grDevices::png(pImg, width = 1400, height = 1400, res = 150)
        tryCatch(pvaluesPlot(cbind(analysis$x$fittedMean$p.val, analysis$x$fittedVar$p.val),
                              c("Differential expression", "Differential variation")),
                 finally = grDevices::dev.off())
      } else { # limma
        n0 <- sum(analysis$x$design[,"Grp2vs1"] == 0)
        n1 <- sum(analysis$x$design[,"Grp2vs1"] == 1)
        p0L <- 1 - analysis$x$proportion
        grDevices::png(fitImg, width = 1200, height = 700, res = 150)
        tryCatch(plotMixtureLimma(analysis$x$coefficients[,2],
                                   sd0 = sqrt(1/n0+1/n1)*sqrt(median(analysis$x$s2.post)),
                                   sd1 = sqrt(1/n0+1/n1 + analysis$x$s2.prior)*sqrt(median(analysis$x$s2.post)),
                                   p0 = p0L, gof = analysis$gofM,
                                   ttl = "Differential Expression", trim = dvxdat$trimpct),
                 finally = grDevices::dev.off())
        grDevices::png(pImg, width = 1400, height = 1400, res = 150)
        tryCatch(pvaluesPlot(matrix(analysis$x$p.value[,2], ncol = 1),
                              "Differential expression"),
                 finally = grDevices::dev.off())
      }
      add(sprintf("![%s fit](%s/%s)", analysisName, imgRelDir, basename(fitImg)))
      add("")
      add(sprintf("![%s p-values](%s/%s)", analysisName, imgRelDir, basename(pImg)))
      add("")
    }
  }

  writeLines(lines, outFile)
  cat("Report written to", outFile, "\n")
  invisible(outFile)
}
