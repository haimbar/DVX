#
# menu.R
#
# The interactive text-based menu-driven command-line interface, DVXMenu(),
# and its supporting helpers. Replaces ui.R/server.R. Structured the same
# way as RCMap::RCMapMenu(): a while(menuLevel >= 0) loop, crayon-styled
# console output, rcmenu()/select.list() for choices, and a mutable
# session list (dvxdat, analogous to RCMap's cmapdat) updated via `<<-`.
#################################################################

#' Detect the current operating system.
#'
#' Used by \code{topLine()} to choose how to clear the screen. Ported from
#' \code{RCMap::getOS()}.
#' @return \code{"windows"}, \code{"Linux"}, or \code{"MacOSX"} (falls back to
#'   \code{.Platform$OS.type} verbatim if neither is detected).
getOS <- function() {
  pl <- tolower(.Platform$OS.type)
  if (pl == "windows")
    return(pl)
  si <- as.list(Sys.info())
  if (tolower(si$sysname) == "linux")
    return("Linux")
  if (tolower(si$sysname) == "darwin")
    return("MacOSX")
  pl
}

#' Print the DVX banner, clearing the screen first.
#'
#' Called at the top of every menu/submenu redraw in \code{DVXMenu()}.
#' Screen-clearing can be disabled for the whole session via
#' \code{DVXMenu(clear_screen = FALSE)} (which sets
#' \code{options(dvx_clear_screen = FALSE)}), useful when a terminal doesn't
#' support ANSI clearing or a scrollable history of menu interactions is
#' wanted instead.
#' @return Called for its side effect (console output). Returns \code{NULL} invisibly.
topLine <- function() {
  if (isTRUE(getOption("dvx_clear_screen", default = TRUE))) {
    if (getOS() == "windows") {
      cat("\014")
    } else {
      cat("\033[2J\033[H")
      cat("\014")
    }
  }
  ver <- tryCatch(as.character(utils::packageVersion("DVX")), error = function(e) "0.1.0")
  cat(blue(underline(bold(sprintf("\nDVX v%s command-line interface.\n", ver)))))
}

#' Interactively choose an \code{.RData} file via a GUI file chooser.
#'
#' Tries \code{tcltk::tk_choose.files()} first, falling back to
#' \code{file.choose()} if \code{tcltk} is unavailable.
#' @param caption Dialog title.
#' @return The chosen file path, or \code{NULL} if the user canceled.
#' @export
choose_file <- function(caption = "Select an ExpressionSet .RData file") {
  if (!interactive())
    stop("choose_file() cannot be used non-interactively")
  path <- NULL
  if (requireNamespace("tcltk", quietly = TRUE)) {
    ## tk_choose.files()'s filter patterns are bare extensions (no "*"
    ## prefix), and multiple extensions for one filter label need separate
    ## rows -- NOT a single semicolon-joined cell (see ?tk_choose.files).
    rdataFilters <- matrix(c("RData files", ".RData",
                             "RData files", ".rda",
                             "RData files", ".Rdata",
                             "All files", "*"), ncol = 2, byrow = TRUE)
    path <- tryCatch(
      tcltk::tk_choose.files(
        caption = caption, multi = FALSE, filters = rdataFilters),
      error = function(e) NULL)
  }
  if (is.null(path) || length(path) == 0 || !nzchar(path)) {
    path <- tryCatch(file.choose(), error = function(e) NULL)
  }
  if (is.null(path) || !nzchar(path)) {
    cat(yellow("No file selected.\n"))
    return(NULL)
  }
  path
}

#' Display a selection menu and read the user's choice.
#'
#' Reads the choice via plain \code{readline()} + string matching, never
#' \code{utils::menu()}'s internal C-level reader (which some terminals/IDE
#' consoles fail to parse correctly for two-digit selections — see
#' \code{NEWS}/commit history). Ported from \code{RCMap::rcmenu()} and used
#' for every menu in this package, not just ones with a pre-selected default.
#' @param choices Character vector of menu item labels.
#' @param graphics Ignored (kept for interface compatibility with
#'   \code{utils::menu()}).
#' @param title Optional title string printed above the menu.
#' @param slctd Integer index of the currently active/default selection,
#'   shown in the prompt as \code{[slctd]}. Pressing Enter with no input
#'   returns \code{slctd} itself (so callers can rely on Enter meaning "use
#'   the default" rather than having to special-case a bare 0). \code{NULL}
#'   (default) shows no default, and Enter then returns 0 as before.
#' @return An integer: the index of the chosen item (1 to
#'   \code{length(choices)}); 0 if the user presses Enter with no
#'   \code{slctd} given (used as "cancel/exit"), or \code{slctd} if the user
#'   presses Enter and a default was given.
rcmenu <- function (choices, graphics = FALSE, title = NULL, slctd = NULL) {
  if (!interactive())
    stop("rcmenu() cannot be used non-interactively")
  nc <- length(choices)
  ## A slctd that doesn't resolve to exactly one valid index (e.g. stale
  ## session state that no longer matches any current choice) is treated the
  ## same as no default, rather than returning integer(0)/NA to the caller.
  hasDefault <- length(slctd) == 1 && !is.na(slctd) && slctd >= 1 && slctd <= nc
  if (length(title) && nzchar(title[1L]))
    cat(title[1L], "\n")
  op <- paste0(format(seq_len(nc)), ": ", choices)
  if (nc > 10L) {
    fop <- format(op)
    nw <- nchar(fop[1L], "w") + 2L
    ncol <- getOption("width") %/% nw
    if (ncol > 1L)
      op <- paste0(fop, c(rep.int("  ", min(nc, ncol) - 1L), "\n"), collapse = "")
  }
  cat("", op, "", sep = "\n")
  repeat {
    prmpt <- "Selection: "
    if (hasDefault)
      prmpt <- "Selection [" %+% as.character(slctd) %+% "] :"
    ind <- readline(prmpt)
    if (nchar(ind) == 0)
      return(if (hasDefault) as.numeric(slctd) else 0)
    if (ind %in% as.character(0:nc))
      return(as.numeric(ind))
    cat(gettext("Choose an item number from the menu, or hit Enter to exit\n"))
  }
}

# Read a number from the console, falling back to `default` (with a message,
# not an error) if the input is blank or not parseable. Guards against
# as.numeric()/as.integer() silently producing NA on bad input and crashing
# a downstream computation (e.g. quantile(), head()) with a cryptic error.
readNumber <- function(prompt, default, asInteger = FALSE) {
  ans <- readline(prompt)
  if (!nzchar(ans))
    return(default)
  val <- suppressWarnings(if (asInteger) as.integer(ans) else as.numeric(ans))
  if (is.na(val)) {
    cat(yellow(sprintf("'%s' is not a valid number; using %s.\n", ans, default)))
    return(default)
  }
  val
}

#' Wrapper around \code{utils::select.list()} for multi-choice submenus.
#'
#' Fixes two cosmetic problems that show up when \code{select.list()} opens
#' its native Tk popup (which it does by default whenever \code{tcltk} is
#' available, e.g. on Windows/Mac and most Linux desktops):
#' \enumerate{
#'   \item Tk cannot render crayon's ANSI escape codes, so a styled title
#'     (e.g. \code{bold("...")}) shows up as literal escape-code text in the
#'     popup instead of bold text. This strips styling from \code{title}
#'     before handing it to Tk.
#'   \item Tk sizes the popup window from the longest choice/title string, so
#'     a list of short choices (e.g. one-word factor levels) produces a
#'     cramped, hard-to-read popup. This pads every choice out to a minimum
#'     display width first, then strips the padding back off the selection
#'     before returning it, so callers still get back exactly the strings in
#'     \code{choices}.
#' }
#' @param choices Character vector of choices.
#' @param multiple Passed through to \code{utils::select.list()}.
#' @param title Optional title (crayon styling, if any, is stripped before
#'   display).
#' @return As \code{utils::select.list()}: the chosen string(s), unpadded, or
#'   \code{""}/\code{character(0)} if canceled.
selectList <- function(choices, multiple = FALSE, title = NULL) {
  if (!is.null(title))
    title <- crayon::strip_style(title)
  titleWidth <- if (is.null(title)) 0L else nchar(title)
  minWidth <- max(30L, titleWidth, nchar(choices))
  padded <- format(choices, width = minWidth)
  sel <- utils::select.list(padded, multiple = multiple, title = title)
  trimws(sel)
}

#' Print the Summary screen's content to the console.
#'
#' Metadata, expression statistics, and factor/numeric phenotype summaries
#' (the console equivalent of the old Shiny app's Summary tab).
#' @param eset An \code{ExpressionSet}.
#' @return Called for its side effect (console output). Returns \code{NULL} invisibly.
showSummary <- function(eset) {
  cat(bold("ExpressionSet metadata\n"))
  print(t(esetInfo(eset)))
  cat(bold("\nGene expression statistics\n"))
  print(matrix(exprsSumm(exprs(eset)), byrow = TRUE, nrow = 1,
               dimnames = list(NULL, c("min","Q1","Median","Q3","max","Mean","Missing"))))
  fSumm <- getPhenoSummaryFactors(eset)
  if (!is.null(fSumm)) {
    colnames(fSumm) <- c("Variable", "Content (counts)")
    cat(bold("\nPhenotype data (factors)\n"))
    print(fSumm, row.names = FALSE)
  }
  nSumm <- getPhenoSummaryNumeric(eset)
  if (!is.null(nSumm)) {
    cat(bold("\nPhenotype data (numeric)\n"))
    print(nSumm)
  }
}

#' The 10 available plot types.
#'
#' Same list and order as the old Shiny app's \code{plotChoices} (server.R).
#' @return A character vector of plot type labels, used both as the Plots
#'   menu choices and as the dispatch key in \code{renderReportPlot()}.
dvxPlotChoices <- function() {
  c("Boxplot", "Histogram", "Flat Histograms",
    "Principal Components", "Heat Map", "Means",
    "Variances", "Coefficients of Variation",
    "Mean vs. Variance", "Bland Altman")
}

#' Prompt for the parameters needed by a given plot type.
#'
#' Interactively asks for whatever factor/level/plot-style choices the given
#' plot type needs (e.g. \code{"Boxplot"} needs one factor; \code{"Means"}
#' needs a factor, a level of it, and Scatterplot-vs-Histogram).
#' @param eset An \code{ExpressionSet}.
#' @param plotType One of \code{dvxPlotChoices()}.
#' @return The parameter vector to pass to the matching \code{Plot*()}
#'   function via \code{renderReportPlot()} (a single \code{TRUE} for
#'   \code{"Flat Histograms"}, which takes no parameters), or \code{NULL} if
#'   the user cancelled one of the prompts.
gatherPlotParams <- function(eset, plotType) {
  pickFactor <- function(promptTitle = "Plot by Factor") {
    fs <- getFactors(eset)
    if (length(fs) == 0) {
      cat(yellow("No factor variables available.\n"))
      return(NULL)
    }
    i <- rcmenu(fs, title = promptTitle)
    if (i == 0) return(NULL)
    fs[i]
  }
  pickLevel <- function(factorName, promptTitle = "Select level") {
    lv <- getLevels(eset, factorName)
    i <- rcmenu(lv, title = promptTitle)
    if (i == 0) return(NULL)
    lv[i]
  }
  pickSorH <- function() {
    i <- rcmenu(c("Scatterplot", "Histogram"), title = "Plot type", slctd = 1)
    if (i == 0) return(NULL)
    c("Scatterplot", "Histogram")[i]
  }

  switch(plotType,
    "Boxplot" = pickFactor(),
    "Histogram" = {
      ss <- getSamples(eset)
      i <- rcmenu(ss, title = "Select Subject ID")
      if (i == 0) NULL else ss[i]
    },
    "Flat Histograms" = TRUE,
    "Principal Components" = pickFactor(),
    "Heat Map" = pickFactor(),
    "Means" = {
      f <- pickFactor(); if (is.null(f)) return(NULL)
      l <- pickLevel(f); if (is.null(l)) return(NULL)
      s <- pickSorH(); if (is.null(s)) return(NULL)
      c(f, l, s)
    },
    "Variances" = {
      f <- pickFactor(); if (is.null(f)) return(NULL)
      l <- pickLevel(f); if (is.null(l)) return(NULL)
      s <- pickSorH(); if (is.null(s)) return(NULL)
      c(f, l, s)
    },
    "Coefficients of Variation" = {
      f <- pickFactor(); if (is.null(f)) return(NULL)
      l <- pickLevel(f); if (is.null(l)) return(NULL)
      s <- pickSorH(); if (is.null(s)) return(NULL)
      c(f, l, s)
    },
    "Mean vs. Variance" = {
      f <- pickFactor(); if (is.null(f)) return(NULL)
      l <- pickLevel(f); if (is.null(l)) return(NULL)
      c(f, l)
    },
    "Bland Altman" = {
      f <- pickFactor(); if (is.null(f)) return(NULL)
      l1 <- pickLevel(f, "Select first level"); if (is.null(l1)) return(NULL)
      l2 <- pickLevel(f, "Select second level"); if (is.null(l2)) return(NULL)
      c(f, l1, l2)
    }
  )
}

#' Print an analysis's model specification.
#'
#' Factor, levels, model, predictors, and annotation (if any) — the console
#' equivalent of the old Shiny app's "Model Specification" panel.
#' @param analysis One element of \code{dvxdat$analyses}.
#' @return Called for its side effect (console output). Returns \code{NULL} invisibly.
showAnalysisSpec <- function(analysis) {
  cat(bold(sprintf("\n%s\n", analysis$name)))
  cat(sprintf("Dataset: %s\n", analysis$dataset))
  cat(sprintf("Differential factor: %s\n", analysis$factorDiffMean))
  cat(sprintf("Baseline level: %s\n", paste(analysis$refLevel, collapse = ", ")))
  cat(sprintf("Treatment level: %s\n", paste(analysis$trtLevel, collapse = ", ")))
  cat(sprintf("Model: %s\n", analysis$mixModel))
  cat(sprintf("Predictors: %s\n", paste(analysis$predictors, collapse = ", ")))
  if (!is.null(analysis$annotation) && nzchar(analysis$annotation))
    cat(sprintf("Annotation: %s\n", analysis$annotation))
  cat("\n")
}

#' Plot the fitted mixture(s) for one analysis.
#'
#' Mean and variance mixtures for L2N/N3, or the single differential-
#' expression mixture for limma.
#' @param analysis One element of \code{dvxdat$analyses}.
#' @param trimpct Trim percentile for the histogram x-axis range (see
#'   \code{plotVarMeanFit()}/\code{plotMixtureLimma()}).
#' @return Called for its side effect (a base graphics plot). Returns \code{NULL} invisibly.
showFittedPlot <- function(analysis, trimpct) {
  if (analysis$mixModel %in% c("N3", "L2N")) {
    plotVarMeanFit(analysis$x, analysis$gofM, analysis$gofV,
                   trim = trimpct, mixturemodel = analysis$mixModel)
  } else {
    n0 <- sum(analysis$x$design[,"Grp2vs1"] == 0)
    n1 <- sum(analysis$x$design[,"Grp2vs1"] == 1)
    p0L <- 1 - analysis$x$proportion
    plotMixtureLimma(analysis$x$coefficients[,2],
                      sd0 = sqrt(1/n0+1/n1)*sqrt(median(analysis$x$s2.post)),
                      sd1 = sqrt(1/n0+1/n1 + analysis$x$s2.prior)*sqrt(median(analysis$x$s2.post)),
                      p0 = p0L, gof = analysis$gofM,
                      ttl = "Differential Expression", trim = trimpct)
  }
}

#' Plot the p-value diagnostic plots for one analysis.
#'
#' One panel for limma (differential expression), two for L2N/N3
#' (differential expression and differential variation).
#' @param analysis One element of \code{dvxdat$analyses}.
#' @return Called for its side effect (a base graphics plot). Returns \code{NULL} invisibly.
showPValuesPlot <- function(analysis) {
  if (analysis$mixModel == "limma") {
    pvaluesPlot(matrix(analysis$x$p.value[,2], ncol = 1), "Differential expression")
  } else {
    pvaluesPlot(cbind(analysis$x$fittedMean$p.val, analysis$x$fittedVar$p.val),
                c("Differential expression", "Differential variation"))
  }
}

#' Build the differential-expression ("Mean") gene table for one analysis.
#'
#' For L2N/N3 analyses, also drops the genes excluded inside
#' \code{VarMeanStatistics()} (zero variance within a compared group) from
#' \code{fData(eset)}, so gene annotation stays row-aligned with the fitted
#' statistics (see \code{runModel()}'s \code{exc} return value). Gene
#' identifiers come from \code{featureNames(eset)} (always present), not from
#' an \code{fData()} column named \code{"ID"} (not guaranteed to exist, and
#' silently produced blank/missing gene identifiers when absent).
#' @param eset The \code{ExpressionSet} the analysis was run on.
#' @param analysis One element of \code{dvxdat$analyses}.
#' @return A data frame of per-gene statistics (with a leading \code{Gene}
#'   column) joined to \code{fData(eset)}.
buildMeanTable <- function(eset, analysis) {
  fd <- fData(eset)
  genes <- featureNames(eset)
  rowNA <- findNAs(exprs(eset))
  if (length(rowNA) > 0) {
    fd <- fd[-rowNA, , drop = FALSE]
    genes <- genes[-rowNA]
  }
  if (analysis$mixModel == "limma") {
    datMean <- analysis$x
    bh <- p.adjust(datMean$p.value[,2], method = "BH")
    ## Same qvalue()-can-fail-on-degenerate-p-values guard as EM() in
    ## fitting.R; see the comment there.
    qv <- tryCatch(
      qvalue(datMean$p.value[,2])$qvalues,
      error = function(e) {
        warning(sprintf(
          "qvalue() failed (%s); using BH-adjusted p-values as an approximate q-value instead.",
          conditionMessage(e)), call. = FALSE)
        bh
      })
    df <- data.frame(round(datMean$t[,2], 4), round(datMean$p.value[,2], 4),
                      round(bh, 4), round(qv, 4), fd)
    colnames(df)[1:4] <- c("dE", "p.val", "bh", "q.val")
  } else {
    datMean <- analysis$x$fittedMean
    exc <- analysis$x$exc
    if (!is.null(exc) && length(exc) > 0) {
      fd <- fd[-exc, , drop = FALSE]
      genes <- genes[-exc]
    }
    df <- data.frame(round(datMean$x, 4), round(datMean$p.val, 4), round(datMean$bh, 4),
                      round(datMean$q.val, 4), round(datMean$b1, 4), round(datMean$b2, 4), fd)
    colnames(df)[1:6] <- c("dE", "p.val", "bh", "q.val", "b1g", "b2g")
  }
  df <- cbind(data.frame(Gene = genes, stringsAsFactors = FALSE), df)
  rownames(df) <- genes
  df
}

#' Build the differential-variation ("Variance") gene table for one analysis.
#'
#' \code{NULL} for limma analyses, which have no variance model. See
#' \code{buildMeanTable()} for the \code{exc}-alignment and gene-identifier
#' notes.
#' @param eset The \code{ExpressionSet} the analysis was run on.
#' @param analysis One element of \code{dvxdat$analyses}.
#' @return A data frame of per-gene statistics (with a leading \code{Gene}
#'   column) joined to \code{fData(eset)}, or \code{NULL} for a limma
#'   analysis.
buildVarTable <- function(eset, analysis) {
  if (analysis$mixModel == "limma")
    return(NULL)
  fd <- fData(eset)
  genes <- featureNames(eset)
  rowNA <- findNAs(exprs(eset))
  if (length(rowNA) > 0) {
    fd <- fd[-rowNA, , drop = FALSE]
    genes <- genes[-rowNA]
  }
  datVar <- analysis$x$fittedVar
  exc <- analysis$x$exc
  if (!is.null(exc) && length(exc) > 0) {
    fd <- fd[-exc, , drop = FALSE]
    genes <- genes[-exc]
  }
  df <- data.frame(round(datVar$x, 4), round(datVar$p.val, 4), round(datVar$bh, 4),
                    round(datVar$q.val, 4), round(datVar$b1, 4), round(datVar$b2, 4), fd)
  colnames(df)[1:6] <- c("log(V1/V0)", "p.val", "bh", "q.val", "b1g", "b2g")
  df <- cbind(data.frame(Gene = genes, stringsAsFactors = FALSE), df)
  rownames(df) <- genes
  df
}

#' Interactive gene-table viewer/exporter.
#'
#' Lets the user pick the Mean (differential expression) or Variance
#' (differential variation) table, view the top N genes sorted by p-value,
#' and optionally save the full table to CSV. Replaces the old Shiny app's
#' \code{DT::renderDataTable} + \code{downloadHandler} pair.
#' @param eset The \code{ExpressionSet} the analysis was run on.
#' @param analysis One element of \code{dvxdat$analyses}.
#' @return Called for its side effects (console output, optionally a CSV
#'   file). Returns \code{NULL} invisibly.
showGenesTable <- function(eset, analysis) {
  repeat {
    choices <- c("Differential expression (Mean)",
                 if (analysis$mixModel != "limma") "Differential variation (Variance)",
                 bold(magenta("Back")))
    ti <- rcmenu(choices, title = bold("  Genes table"))
    if (ti == 0 || ti == length(choices))
      return(invisible(NULL))
    tbl <- if (choices[ti] == "Differential expression (Mean)")
      buildMeanTable(eset, analysis) else buildVarTable(eset, analysis)
    tbl <- tbl[order(tbl$p.val),]
    n <- readNumber("How many top genes to display [20]: ", 20L, asInteger = TRUE)
    print(utils::head(tbl, n))
    sv <- rcmenu(c("Yes", "No"), title = "Save the full table to CSV?", slctd = 2)
    if (sv == 1) {
      defaultName <- sprintf("genes_%s.csv", gsub(" ", "-", analysis$name))
      fn <- readline(sprintf("Filename [%s]: ", defaultName))
      if (!nzchar(fn)) fn <- defaultName
      ## row.names = FALSE: the Gene column (added in buildMeanTable()/
      ## buildVarTable()) already carries the identifier; writing row names
      ## too would just duplicate it under a blank header.
      utils::write.csv(tbl, fn, row.names = FALSE)
      cat(green(sprintf("Saved to %s\n", fn)))
    }
    readline("Press Enter to continue. ")
  }
}

#' DVX command-line interface.
#'
#' The main entry point of the package. Run \code{DVXMenu()} to load an
#' \code{ExpressionSet}, explore it, filter/transform it, fit differential
#' variation/expression models, review results, and save a Markdown report,
#' all through a hierarchical text-based menu (no R code required). Structured
#' the same way as \code{RCMap::RCMapMenu()}.
#' @param clear_screen Whether to clear the console before each menu (default
#'   \code{TRUE}). Set to \code{FALSE} if your terminal does not support
#'   screen clearing, or to keep a scrollable history of menu interactions.
#' @return Called for its side effects. Saves the session to a
#'   \code{<dataset>.DVXSession.RData} file next to the data file before
#'   exiting (see \code{sessionFilePath()}). Returns \code{NULL} invisibly.
#' @importFrom crayon bold red blue green yellow cyan magenta silver underline "%+%"
#' @importFrom utils select.list head write.csv packageVersion
#' @importFrom Biobase fData featureNames
#' @importFrom qvalue qvalue
#' @importFrom stats p.adjust median
#' @export
DVXMenu <- function(clear_screen = TRUE) {
  old_opt <- options(dvx_clear_screen = isTRUE(clear_screen))
  on.exit(options(old_opt), add = TRUE)
  menuLevel <- 0
  while (menuLevel >= 0) {
    topLine()

    if (menuLevel == 0) {
      show_all <- exists("dvxdat") && !is.null(dvxdat$eset)
      mainmenu <- rcmenu(c(
        ifelse(show_all, "Load a data set", bold("Load a data set")),
        ifelse(show_all, "Summary", silver("Summary")),
        ifelse(show_all, "Plots", silver("Plots")),
        ifelse(show_all, "Filter/Transform", silver("Filter/Transform")),
        ifelse(show_all, "Save data set", silver("Save data set")),
        ifelse(show_all, "Analyze", silver("Analyze")),
        ifelse(show_all, "Results", silver("Results")),
        ifelse(show_all, "Save report", silver("Save report")),
        bold(magenta("R prompt"))), title = bold("  Main menu"))

      if (mainmenu %in% c(0, 9))
        menuLevel <- -1
      if (mainmenu == 1) {
        tryCatch(
          loadDVXData(),
          error = function(e) {
            cat(red(bold("\nError loading data set: ")) %+% red(conditionMessage(e)) %+% "\n")
            readline("Press Enter to return to the main menu. ")
          }
        )
        menuLevel <- 0
      }
      if (!exists("dvxdat") || is.null(dvxdat$eset))
        next
    }

    ## Summary
    if (mainmenu == 2) {
      topLine()
      showSummary(dvxdat$eset)
      readline("\nPress Enter to return to the main menu. ")
      menuLevel <- 0
    }

    ## Plots
    if (mainmenu == 3) {
      repeat {
        topLine()
        plotChoices <- dvxPlotChoices()
        plotmenu <- rcmenu(c(blue(plotChoices), bold(magenta("Main menu"))),
                         title = bold("  Plots"))
        if (plotmenu %in% c(0, length(plotChoices) + 1)) {
          menuLevel <- ifelse(plotmenu == 0, -1, 0)
          break
        }
        plotType <- plotChoices[plotmenu]
        eset <- dvxdat$eset
        plotItem <- gatherPlotParams(eset, plotType)
        if (is.null(plotItem))
          next
        plotErr <- tryCatch({ renderReportPlot(eset, plotType, plotItem); NULL },
                            error = function(e) conditionMessage(e))
        if (!is.null(plotErr)) {
          cat(red(sprintf("\nCould not draw this plot: %s\n", plotErr)))
          readline("Press Enter to continue. ")
          next
        }
        incl <- rcmenu(c("Yes", "No"), title = "Include this plot in the report?", slctd = 2)
        if (incl == 1) {
          dvxdat$reportPlots <<- saveResult(plotType, plotItem, dvxdat$reportPlots)
          cat(green("Flagged for the report.\n"))
        }
        readline("Press Enter to continue. ")
      }
    }

    ## Filter/Transform
    if (mainmenu == 4) {
      repeat {
        topLine()
        ft <- dvxdat$ftParams
        cat(bold("Current filter/transform settings:\n"))
        cat(sprintf("  Exclude subjects with NA in: %s\n", ft$subjectFilter))
        cat(sprintf("  Feature filter: %s(x) %s %s\n", ft$exprsFilterFun, ft$exprsFilterOp, ft$filterthreshold))
        cat(sprintf("  Transform: %s (param=%s)\n", ft$exprsXform, ft$chooseXformParam))
        cat(sprintf("  Equal medians across samples: %s\n\n", isTRUE(ft$centerAll)))

        ftmenu <- rcmenu(c("Set subject-exclusion variable",
                         "Set feature-exclusion criterion",
                         "Set transform",
                         "Toggle equal medians across samples",
                         "Apply and preview",
                         bold(magenta("Main menu"))), title = bold("  Filter/Transform"))
        if (ftmenu %in% c(0, 6)) {
          menuLevel <- ifelse(ftmenu == 0, -1, 0)
          break
        }
        if (ftmenu == 1) {
          vars <- c("Any", getVars(dvxdat$esetRaw))
          i <- rcmenu(vars, title = "Exclude subjects with NA in variable",
                     slctd = which(vars == ft$subjectFilter))
          if (i > 0) dvxdat$ftParams$subjectFilter <<- vars[i]
        }
        if (ftmenu == 2) {
          funcs <- c("none","min","max","mean","median","IQR","var")
          i <- rcmenu(funcs, title = "Function", slctd = which(funcs == ft$exprsFilterFun))
          if (i > 0) dvxdat$ftParams$exprsFilterFun <<- funcs[i]
          ops <- c("","<=",">=","<",">","==","!=")
          j <- rcmenu(ops, title = "Operator", slctd = which(ops == ft$exprsFilterOp))
          if (j > 0) dvxdat$ftParams$exprsFilterOp <<- ops[j]
          dvxdat$ftParams$filterthreshold <<- readNumber(
            sprintf("Threshold [%s]: ", ft$filterthreshold), ft$filterthreshold)
        }
        if (ftmenu == 3) {
          xf <- c("identity","log2(c+x)","Gaussian noise(0,c=sd)")
          i <- rcmenu(xf, title = "Transform feature data", slctd = which(xf == ft$exprsXform))
          if (i > 0) dvxdat$ftParams$exprsXform <<- xf[i]
          dvxdat$ftParams$chooseXformParam <<- readNumber(
            sprintf("Parameter c [%s]: ", ft$chooseXformParam), ft$chooseXformParam)
        }
        if (ftmenu == 4) {
          dvxdat$ftParams$centerAll <<- !isTRUE(ft$centerAll)
        }
        if (ftmenu == 5) {
          dvxdat$eset <<- applyFilterTransform(dvxdat$esetRaw, dvxdat$ftParams)
          flatHist(exprs(dvxdat$eset))
          cat(green("\nFilter/transform applied.\n"))
          readline("Press Enter to continue. ")
        }
      }
    }

    ## Save data set
    if (mainmenu == 5) {
      topLine()
      eset <- dvxdat$eset
      vars <- getVars(eset)
      samples <- getSamples(eset)
      fileName <- readline("Save as [temp.RData]: ")
      if (!nzchar(fileName)) fileName <- "temp.RData"
      keepVars <- selectList(vars, multiple = TRUE, title = bold("Select predictors to keep"))
      keepSamples <- selectList(samples, multiple = TRUE, title = bold("Select subjects to keep"))
      cat("Enter a description of the data set (optional):\n")
      description <- readline()
      tryCatch({
        saveDataset(eset, fileName, keepVars, keepSamples, description)
        cat(green(sprintf("\nSaved to %s\n", fileName)))
      }, error = function(e) cat(red(conditionMessage(e)), "\n"))
      readline("Press Enter to return to the main menu. ")
      menuLevel <- 0
    }

    ## Analyze
    if (mainmenu == 6) {
      topLine()
      eset <- dvxdat$eset
      factors <- getFactors(eset)
      if (length(factors) == 0) {
        cat(yellow("No factor variables available for analysis.\n"))
        readline("Press Enter to return to the main menu. ")
        menuLevel <- 0
      } else {
        fi <- rcmenu(factors, title = bold("Select a differential factor"))
        if (fi == 0) {
          menuLevel <- 0
        } else {
          factorDiffMean <- factors[fi]
          lvls <- getLevels(eset, factorDiffMean)
          refLevel <- selectList(lvls, multiple = TRUE, title = bold("Select baseline level(s)"))
          trtLevel <- selectList(setdiff(lvls, refLevel), multiple = TRUE,
                                  title = bold("Select treatment level(s)"))
          if (length(refLevel) == 0 || length(trtLevel) == 0) {
            cat(yellow("Both a baseline and a treatment level are required.\n"))
            readline("Press Enter to return to the main menu. ")
            menuLevel <- 0
          } else {
            mi <- rcmenu(c("L2N", "N3", "limma"), title = bold("Method"), slctd = 1)
            fittedModel <- if (mi == 0) "L2N" else c("L2N","N3","limma")[mi]
            trimpct <- readNumber(sprintf("Trim percentile [%s]: ", dvxdat$trimpct), dvxdat$trimpct)
            preds <- setdiff(getFactors(eset), factorDiffMean)
            predictors <- character(0)
            if (length(preds) > 0)
              predictors <- selectList(preds, multiple = TRUE,
                                        title = bold("Select additional predictors (optional)"))
            cat("\nFitting model...\n")
            name <- tryCatch(
              runAnalysis(eset, factorDiffMean, refLevel, trtLevel, predictors,
                         fittedModel, trimpct),
              error = function(e) { cat(red(conditionMessage(e)), "\n"); NULL })
            if (!is.null(name))
              cat(green(sprintf("\n%s complete.\n", name)))
            readline("Press Enter to return to the main menu. ")
            menuLevel <- 0
          }
        }
      }
    }

    ## Results
    if (mainmenu == 7) {
      repeat {
        topLine()
        if (length(dvxdat$analyses) == 0) {
          cat(yellow("No analyses have been run yet. Use Analyze first.\n"))
          readline("Press Enter to return to the main menu. ")
          menuLevel <- 0
          break
        }
        analysisNames <- names(dvxdat$analyses)
        ai <- rcmenu(c(analysisNames, bold(magenta("Main menu"))), title = bold("  Results"))
        if (ai %in% c(0, length(analysisNames) + 1)) {
          menuLevel <- ifelse(ai == 0, -1, 0)
          break
        }
        analysisName <- analysisNames[ai]
        dvxdat$currentAnalysis <<- analysisName
        repeat {
          topLine()
          analysis <- dvxdat$analyses[[analysisName]]
          showAnalysisSpec(analysis)
          inReport <- analysisName %in% dvxdat$reportAnalyses
          choices <- c("View fitted histograms", "View p-values plot",
                      "View top genes / save table to CSV",
                      "Rename analysis", "Add/edit annotation",
                      ifelse(inReport, "Remove from report", "Include in report"),
                      "Delete analysis", bold(magenta("Back to analysis list")))
          ri <- rcmenu(choices, title = bold("  Analysis actions"))
          if (ri == 0) { menuLevel <- -1; break }
          if (ri == length(choices)) break
          if (ri == 1) { showFittedPlot(analysis, dvxdat$trimpct); readline("Press Enter to continue. ") }
          if (ri == 2) { showPValuesPlot(analysis); readline("Press Enter to continue. ") }
          if (ri == 3) { showGenesTable(dvxdat$eset, analysis) }
          if (ri == 4) {
            newName <- readline(sprintf("New name [%s]: ", analysisName))
            if (nzchar(newName) && newName != analysisName && !(newName %in% names(dvxdat$analyses))) {
              dvxdat$analyses[[newName]] <<- dvxdat$analyses[[analysisName]]
              dvxdat$analyses[[newName]]$name <<- newName
              dvxdat$analyses[[analysisName]] <<- NULL
              if (identical(dvxdat$currentAnalysis, analysisName))
                dvxdat$currentAnalysis <<- newName
              if (analysisName %in% dvxdat$reportAnalyses)
                dvxdat$reportAnalyses <<- c(setdiff(dvxdat$reportAnalyses, analysisName), newName)
              analysisName <- newName
            }
          }
          if (ri == 5) {
            cat(sprintf("Annotation [%s]:\n", ifelse(is.null(analysis$annotation), "", analysis$annotation)))
            ann <- readline()
            if (nzchar(ann)) dvxdat$analyses[[analysisName]]$annotation <<- ann
          }
          if (ri == 6) {
            if (inReport) {
              dvxdat$reportAnalyses <<- setdiff(dvxdat$reportAnalyses, analysisName)
              cat(yellow("Removed from report.\n"))
            } else {
              dvxdat$reportAnalyses <<- union(dvxdat$reportAnalyses, analysisName)
              cat(green("Flagged for the report.\n"))
            }
          }
          if (ri == 7) {
            conf <- rcmenu(c("Yes", "No"), title = sprintf("Delete '%s'? This cannot be undone.", analysisName), slctd = 2)
            if (conf == 1) {
              dvxdat$analyses[[analysisName]] <<- NULL
              dvxdat$reportAnalyses <<- setdiff(dvxdat$reportAnalyses, analysisName)
              if (identical(dvxdat$currentAnalysis, analysisName))
                dvxdat$currentAnalysis <<- NULL
              break
            }
          }
        }
        if (menuLevel == -1) break
      }
    }

    ## Save report
    if (mainmenu == 8) {
      topLine()
      cat(bold("Plots flagged for the report:\n"))
      if (length(dvxdat$reportPlots) == 0) {
        cat(silver("  (none)\n"))
      } else {
        for (pt in names(dvxdat$reportPlots))
          for (item in dvxdat$reportPlots[[pt]])
            cat(sprintf("  - %s (%s)\n", pt, paste(item, collapse = ", ")))
      }
      cat(bold("\nAnalyses flagged for the report:\n"))
      if (length(dvxdat$reportAnalyses) == 0) {
        cat(silver("  (none)\n"))
      } else {
        cat(paste0("  - ", dvxdat$reportAnalyses, collapse = "\n"), "\n")
      }
      if (length(dvxdat$reportPlots) == 0 && length(dvxdat$reportAnalyses) == 0) {
        cat(yellow("\nNothing has been flagged. Use the Plots and Results menus to flag items first.\n"))
        readline("Press Enter to return to the main menu. ")
      } else {
        fn <- readline("\nReport filename [report.md]: ")
        if (!nzchar(fn)) fn <- "report.md"
        buildReport(fn)
        readline("Press Enter to return to the main menu. ")
      }
      menuLevel <- 0
    }
  }

  if (exists("dvxdat") && !is.null(dvxdat$eset) && !is.null(dvxdat$dataFile)) {
    sessionFile <- sessionFilePath(dvxdat$dataFile)
    save(dvxdat, file = sessionFile)
    cat(sprintf("\nSession saved to %s\n", sessionFile))
  }
  invisible(NULL)
}
