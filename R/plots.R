#
#   plots.R
#
#   Graphics functions
#################################################################

#' Boxplots of expression values for all samples, colored by a factor.
#' @param eset An \code{ExpressionSet}.
#' @param factorBoxplot Name of the phenotype factor used to color samples.
#' @return Called for its side effect (a base graphics plot). Returns \code{NULL} invisibly.
#' @export
PlotBoxplot <- function(eset, factorBoxplot) {
  col <- which(colnames(pData(eset)) == factorBoxplot)
  if (length(col) == 1) {
    tmp <- addNullLevel(pData(eset)[[col]], ifany=TRUE)
    lvls <- as.character(substr(getLevels(eset,factorBoxplot),1,20))
    cols <- as.integer(tmp)
    def.par <- par(no.readonly = TRUE)
    par(mar = c(4,5,0,0), las = 1)
    Edata <- rmNAs(exprs(eset))
    D <- max(Edata) - min(Edata)
    # if there are too many sample, the plot is not large enough to
    # contain sample names
    if(length(cols) > 60) {
      boxplot(Edata,border=cols,cex=0.3,horizontal=TRUE,
              names=rep("",length(cols)),
              ylim=c(min(Edata),max(Edata)+0.3*D),axes=F)
    } else {
      boxplot(Edata,border=cols,cex=0.5,horizontal=TRUE,
              ylim=c(min(Edata)-0.2*D,max(Edata)+0.3*D),
              axes=F,cex=0.7)
      text(min(Edata)-0.2*D,1:length(colnames(Edata)),
           substr(colnames(Edata),1,10),pos=4,col="grey33",cex=0.8)
    }
    axis(1,at=format(seq(min(Edata),max(Edata),length=10),
                     digits=2))
    x0 <- max(Edata)
    y0 <- ncol(Edata)
    H <- y0/40
    rect(x0, y0-(1+length(lvls))*H-0.5*H, x0+0.5*D, y0+0.5*H,
         col = "antiquewhite",border = 0)

    text(x0+abs(x0)*0.02, y0+0.25*H, bquote(underline(.(substr(factorBoxplot,1,20)))),
         adj=c(0,1), col="brown",font=2)
    for (i in 1:length(lvls)) {
      text(x0+abs(x0)*0.02, y0-i*H, lvls[i], col=i,adj=c(0,1))
    }
    if(max(Edata) * min(Edata) < 0)
      abline(v=0,col="grey50",lty=2)
    par(def.par)
  }
}

#' Histogram of expression values for one sample.
#' @param eset An \code{ExpressionSet}.
#' @param sample Name of the sample (subject) to plot.
#' @return Called for its side effect (a base graphics plot). Returns \code{NULL} invisibly.
#' @export
PlotHistogram <- function(eset, sample) {
  Edata <- rmNAs(exprs(eset))
  i <- which(colnames(Edata) == sample)
  if (length(i) == 0)
    i <- 1
  brks <- min(80,max(20,floor(dim(Edata)[1]/80)))
  hist(Edata[,i],breaks=brks,main=colnames(Edata)[i],
       freq=FALSE, xlab="Expression value",
       xlim=c(min(Edata),max(Edata)))
}

#' "Flat histogram" of expression values across all samples.
#'
#' Converts the per-sample 2-D histogram of expression values into a 1-D
#' heatmap-style plot, where color intensity encodes density.
#' @param M Numeric matrix of expression values (features x samples).
#' @return Called for its side effect (a base graphics plot). Returns \code{NULL} invisibly.
#' @export
flatHist <- function(M) {
  # First, find any values that repeat too many times (the data
  # is not expected to have a point-mass)
  M <- rmNAs(M)
  G <- dim(M)[1]
  N <- dim(M)[2]
  if (G == 0) {
    plot(1, type="n", axes=F, xlab="", ylab="",
         main="0 features selected", col.main = 2)
  } else {
    NC <- 20
    clrs <- c("white",rev(heat.colors(NC+4)[1:NC+1]))
    # determine the number of breaks in the histogram (based on the
    # total number of features. Allow more breaks if there are many features.)
    L <- 120
    if (G < 1000 )
      L <- 80
    if (G < 100 )
      L <- 40
    brks <- seq(min(M),max(M),length=L)
    hists <- apply(M,2,hist,plot=F,breaks=brks)
    dns <- matrix(0,L-1,N)
    cols <- dns
    for (cl in 1:N) {
      dns[,cl] <- hists[[cl]]$density/sum(hists[[cl]]$density)
    }
    mx <- max(dns)
    dns <- dns/mx
    qs <- quantile(unique(sort(as.vector(dns))),seq(0,1,length=NC))
    krnkrqs <- t(kronecker(t(qs),rep(1,L-1)))
    for (cl in 1:N) {
      krnkr <- kronecker(t(dns[,cl]),rep(1,20))
      cols[,cl] <- colSums(krnkr > krnkrqs)
    }
    D <- brks[L] - brks[1]
    plot(c(brks[1],brks[L]+0.2*D),c(0,N*1.2),col="white",axes=F,
         xlab="",ylab="",main="")
    image(brks,1:N,cols,axes=F,xlab="",ylab="",col=clrs,add=TRUE)
    lines(c(brks[1],brks[L]),c(0,0),col="gray33")
    lines(c(median(M),median(M)),c(0.5,ncol(M)+0.5),col="lightblue",
          lwd=2,lty=3)
    minexp <- round(min(M),digits=2)
    maxexp <- round(max(M),digits=2)
    showText <- c(minexp,maxexp)
    text(showText,-0.5, showText,cex=0.8)
    text(0.7*par("usr")[1]+0.3*par("usr")[2],par("usr")[4],pos=1,
         sprintf("No. of selected features %d.\nNumber of selected subjects %d.",
                 dim(M)[1],dim(M)[2]))
    if (N <= 60) # show sample IDs, if not too many
      text(brks[L]+0.05*D,1:N,substr(colnames(M),1,12),cex=0.75)
  }
}

#' Principal components plot (PC1 vs PC2), colored by a factor.
#' @param eset An \code{ExpressionSet}.
#' @param factorPC Name of the phenotype factor used to color samples.
#' @return Called for its side effect (a base graphics plot). Returns \code{NULL} invisibly.
#' @export
PlotPC <- function(eset, factorPC) {
  col <- which(colnames(pData(eset)) == factorPC)
  if (length(col) == 1) {
    tmp <- addNullLevel(pData(eset)[[col]], ifany=TRUE)
    lvls <- substr(getLevels(eset,factorPC),1,20)
    cols <- as.integer(tmp)
    if (length(lvls) > 0) {
      pca <- prcomp(t(rmNAs(exprs(eset))))
      pctvar <- 100*pca$sdev^2/sum(pca$sdev^2)
      marg <- (max(pca$x[,1]) - min(pca$x[,1]))/5
      plot(pca$x[,1],pca$x[,2],col=0,axes=F,
           xlab=sprintf("PC1 (%2.1f%s)",pctvar[1],"%"),
           ylab=sprintf("PC2 (%2.1f%s)",pctvar[2],"%"),
           xlim=c(min(pca$x[,1]),max(pca$x[,1])+marg*2),
           ylim=c(min(pca$x[,2]),max(pca$x[,2])))
      points(pca$x[,1],pca$x[,2],col=cols,pch=LETTERS[cols],asp=1, cex=1)
      abline(h=0,lty=2,col="grey33")
      abline(v=0,lty=2,col="grey33")
      x0 <- max(pca$x[,1])
      y0 <- max(pca$x[,2])
      ystep <- (max(pca$x[,2]) - min(pca$x[,2]))/12
      rect(x0, y0-(length(lvls)+0.5)*ystep, x0+marg*1.7, y0+0.5*ystep,
           col = "antiquewhite",border = 0)
      text(x0+marg/10, y0, bquote(underline(.(substr(factorPC,1,20)))),
           adj=c(0,0.5),col="brown", font=2)
      for (i in 1:length(lvls)) {
        text(x0+marg/10, y0-i*ystep, lvls[i], col=i,adj=c(0,0.5))
      }
    }
  }
}

#' Histogram or scatter plot of per-gene means for one factor level.
#' @param eset An \code{ExpressionSet}.
#' @param factorMeans Name of the phenotype factor.
#' @param MeansLevel The level of \code{factorMeans} to plot.
#' @param plotOrHistMeans Either \code{"Scatterplot"} or \code{"Histogram"}.
#' @return Called for its side effect (a base graphics plot). Returns \code{NULL} invisibly.
#' @export
PlotMeans <- function(eset, factorMeans, MeansLevel, plotOrHistMeans) {
  col <- which(colnames(pData(eset)) == factorMeans)
  if (length(col) == 1) {
    subjectData <- addNullLevel(pData(eset)[[col]],ifany=TRUE)
    cols <- as.integer(subjectData)
    lvls <- levels(subjectData)
    if (length(lvls) > 0) {
      Edata <- rmNAs(exprs(eset))
      means <- rowMeans(Edata)
      i <- which(lvls == MeansLevel)
      sset <- which(subjectData == lvls[i])
      if (plotOrHistMeans == "Histogram") {
        brks <- min(80,floor(dim(Edata)[1]/100))
        hist(rowMeans(Edata[,sset,drop=FALSE]),breaks=brks,xlab="mean",
             main=paste(substr(factorMeans,1,20),"=",lvls[i]),
             xlim=c(min(means),max(means)),col="wheat",border="white",
             freq=FALSE)
      } else {
        plot(rowMeans(Edata[,sset,drop=FALSE]),cex=0.5,ylab="mean",
             xlab="Feature #",main=paste(substr(factorMeans,1,20),"=",lvls[i]),
             ylim=c(min(means),max(means)),col="tan1",axes=F,pch=19)
        axis(1); axis(2)
      }
    }
  }
}

#' Histogram or scatter plot of per-gene log-variances for one factor level.
#'
#' Variance is undefined for a level with fewer than 2 samples; rather than
#' erroring, a message is shown in place of the plot in that case.
#' @param eset An \code{ExpressionSet}.
#' @param factorVariances Name of the phenotype factor.
#' @param VariancesLevel The level of \code{factorVariances} to plot.
#' @param plotOrHistVariances Either \code{"Scatterplot"} or \code{"Histogram"}.
#' @return Called for its side effect (a base graphics plot). Returns \code{NULL} invisibly.
#' @export
PlotVariances <- function(eset, factorVariances, VariancesLevel, plotOrHistVariances) {
  col = which(colnames(pData(eset)) == factorVariances)
  if (length(col) == 1) {
    subjectData <- addNullLevel(pData(eset)[[col]],ifany=TRUE)
    lvls <- levels(subjectData)
    if (length(lvls) > 0) {
      i <- which(lvls == VariancesLevel)
      sset <- which(subjectData == lvls[i])
      if (length(sset) < 2) {
        plot(1, type="n", axes=FALSE, xlab="", ylab="",
             main=sprintf("'%s' has fewer than 2 samples for '%s';\nvariance is undefined.",
                          substr(factorVariances,1,20), lvls[i]), col.main=2, cex.main=0.9)
        return(invisible(NULL))
      }
      Edata <- rmNAs(exprs(eset))
      vars <- log(apply(Edata,1,"var"))
      exc <- which(vars == -Inf)
      if(length(exc) > 0)
        vars <- vars[-exc]
      if (plotOrHistVariances == "Histogram") {
        brks <- min(80,floor(dim(Edata)[1]/100))
        hist(log(apply(Edata[,sset,drop=FALSE],1,"var")),breaks=brks,
             xlab="log(variance)",
             main=paste(substr(factorVariances,1,20),"=",
                        lvls[i]),xlim=c(min(vars),max(vars)),
             col="wheat",border="white",freq=FALSE)
      } else {
        plot(log(apply(Edata[,sset,drop=FALSE],1,"var")),cex=0.5,
             ylab="log(variance)", xlab="Feature #",pch=19,
             main=paste(substr(factorVariances,1,20),"=",lvls[i]),
             ylim=c(min(vars),max(vars)),col="tan1",axes=F)
        axis(1); axis(2)
      }
    }
  }
}

#' Histogram or scatter plot of per-gene coefficients of variation.
#'
#' The coefficient of variation is undefined for a level with fewer than 2
#' samples; rather than erroring, a message is shown in place of the plot in
#' that case.
#' @param eset An \code{ExpressionSet}.
#' @param factorCV Name of the phenotype factor.
#' @param CVLevel The level of \code{factorCV} to plot.
#' @param plotOrHistCV Either \code{"Scatterplot"} or \code{"Histogram"}.
#' @return Called for its side effect (a base graphics plot). Returns \code{NULL} invisibly.
#' @export
PlotCV <- function(eset, factorCV, CVLevel, plotOrHistCV) {
  col <- which(colnames(pData(eset)) == factorCV)
  if (length(col) == 1) {
    subjectData <- addNullLevel(pData(eset)[[col]],ifany=TRUE)
    lvls <- levels(subjectData)
    Edata <- rmNAs(exprs(eset))
    if (length(lvls) > 0) {
      i <- which(lvls == CVLevel)
      sset <- which(subjectData == lvls[i])
      if (length(sset) < 2) {
        plot(1, type="n", axes=FALSE, xlab="", ylab="",
             main=sprintf("'%s' has fewer than 2 samples for '%s';\nCV is undefined.",
                          substr(factorCV,1,20), lvls[i]), col.main=2, cex.main=0.9)
        return(invisible(NULL))
      }
      xlm <- c(min((apply(Edata,1,"sd")/abs(apply(Edata,1,"mean")))),
               max((apply(Edata,1,"sd")/abs(apply(Edata,1,"mean")))))
      if (plotOrHistCV == "Histogram") {
        brks <- min(80,floor(dim(Edata)[1]/100))
        hist((apply(Edata[,sset,drop=FALSE],1,"sd")/abs(rowMeans(Edata[,sset,drop=FALSE]))),
             breaks=brks,xlab="CV",
             main=paste(substr(factorCV,1,20),"=",lvls[i]),xlim=xlm,
             col="wheat",border="white",freq=FALSE)
      } else {
        plot((apply(Edata[,sset,drop=FALSE],1,"sd")/abs(rowMeans(Edata[,sset,drop=FALSE]))),
             cex=0.5,ylab="CV",pch=19,
             xlab="Feature #",main=paste(substr(factorCV,1,20),"=",lvls[i]),
             ylim=c(0,xlm[2]),col="tan1",axes=F)
        axis(1); axis(2)
      }
    }
  }
}

#' Scatter plot of per-gene mean vs. log-variance for one factor level.
#'
#' Variance is undefined for a level with fewer than 2 samples; rather than
#' erroring (or silently plotting NAs), a message is shown in place of the
#' plot in that case.
#' @param eset An \code{ExpressionSet}.
#' @param factorMV Name of the phenotype factor.
#' @param MVLevel The level of \code{factorMV} to plot.
#' @return Called for its side effect (a base graphics plot). Returns \code{NULL} invisibly.
#' @export
PlotMV <- function(eset, factorMV, MVLevel) {
  col <- which(colnames(pData(eset)) == factorMV)
  if (length(col) == 1) {
    subjectData = addNullLevel(pData(eset)[[col]],ifany=TRUE)
    lvls <- levels(subjectData)
    Edata <- rmNAs(exprs(eset))
    if (length(lvls) > 0) {
      i <- which(lvls == MVLevel)
      sset <- which(subjectData == lvls[i])
      if (length(sset) < 2) {
        plot(1, type="n", axes=FALSE, xlab="", ylab="",
             main=sprintf("'%s' has fewer than 2 samples for '%s';\nvariance is undefined.",
                          substr(factorMV,1,20), lvls[i]), col.main=2, cex.main=0.9)
        return(invisible(NULL))
      }
      xlm <- c(1e6,0)
      ylm <- c(1e6,0)
      for (l in 1:length(lvls)) {
        ssetl <- which(subjectData == lvls[l])
        if (length(ssetl) < 2) next  # variance undefined for this level; skip for axis range
        mc <- rowMeans(Edata[,ssetl,drop=FALSE])
        vc <- log(apply(Edata[,ssetl,drop=FALSE],1,"var"))
        xlm[1] <- min(xlm[1],min(mc))
        xlm[2] <- max(xlm[2],max(mc))
        ylm[1] <- min(ylm[1],min(vc))
        ylm[2] <- max(ylm[2],max(vc))
      }
      mc <- rowMeans(Edata[,sset,drop=FALSE])
      vc <- apply(Edata[,sset,drop=FALSE],1,"var")
    }
    plot(mc, log(vc),main=paste(substr(factorMV,1,20),"=",lvls[i]), xlim=xlm,
         ylim=ylm,xlab="Mean",ylab="log-Variance",cex=0.7,col="tan1",
         pch=19,axes=F)
    axis(1); axis(2)
  }
}

#' Bland-Altman plot comparing two levels of a factor.
#' @param eset An \code{ExpressionSet}.
#' @param factorBAg Name of the phenotype factor.
#' @param BAgLevel1 First level to compare.
#' @param BAgLevel2 Second level to compare.
#' @return Called for its side effect (a base graphics plot). Returns \code{NULL} invisibly.
#' @export
PlotBA <- function(eset, factorBAg, BAgLevel1, BAgLevel2) {
  col <- which(colnames(pData(eset)) == factorBAg)
  if (length(col) == 1) {
    subjectData <- addNullLevel(pData(eset)[[col]],ifany=TRUE)
    cols <- as.integer(subjectData)
    lvls <- levels(subjectData)
    xlm <- c(1e6,0)
    ylm <- c(1e6,0)
    if (length(lvls) > 0) {
      Edata <- rmNAs(exprs(eset))
      i <- which(lvls == BAgLevel1)
      sseti <- which(subjectData == lvls[i])
      mci <- rowMeans(Edata[,sseti,drop=FALSE])
      for (j in setdiff(seq(1,length(lvls)),i)) {
        ssetj <- which(subjectData == lvls[j])
        mcj <- rowMeans(Edata[,ssetj,drop=FALSE])
        xlm[1] <- min(xlm[1],min((mci+mcj)/2))
        xlm[2] <- max(xlm[2],max((mci+mcj)/2))
        ylm[1] <- min(ylm[1],-max(abs(mci-mcj)))
        ylm[2] <- max(ylm[2],max(abs(mci-mcj)))
      }
      j <- which(lvls == BAgLevel2)
      ssetj <- which(subjectData == lvls[j])
      mcj <- rowMeans(Edata[,ssetj,drop=FALSE])
      if (is.finite(max(mci+mcj))) {
        plot((mci+mcj)/2, mci-mcj ,pch=19,col="tan1",axes=F,
             main=sprintf("%s: %s vs. %s",substr(factorBAg,1,20),
                          substr(lvls[i],1,20),substr(lvls[j],1,20)),
             xlab="Average",ylab="Difference",cex=0.5,xlim=xlm,ylim=ylm)
        axis(1); axis(2)
        abline(h=0,col=2)
      }
    }
  }
}

#' Heatmap of expression levels, with samples colored by a factor.
#' @param eset An \code{ExpressionSet}.
#' @param factorHM Name of the phenotype factor used to color samples.
#' @return Called for its side effect (a base graphics plot). Returns \code{NULL} invisibly.
#' @export
PlotHM <- function(eset,factorHM) {
  # add more colors if a factor has more than 5 levels:
  colList <- c("violetred1","turquoise1","grey33","tan1","springgreen1")
  col <- which(colnames(pData(eset)) == factorHM)
  cols <- pData(eset)[,col]
  Edata <- rmNAs(exprs(eset))
  if (length(cols) == dim(Edata)[2]) {
    cols = colList[cols]
    if (dim(Edata)[2] > 60)
      heatmap(Edata, Rowv = NA,labRow=NA,labCol=NA,ColSideColors=cols)
    else
      heatmap(Edata, Rowv = NA,labRow=NA,ColSideColors=cols)
  }
}

#' Histograms of the raw mean-difference and log-variance-ratio statistics
#' (before any mixture model is fit).
#' @param hists A list with elements \code{mx} (mean differences), \code{vx}
#'   (log-variance ratios), \code{trt} and \code{base} (group labels).
#' @param trim Fraction of extreme values trimmed from the histogram x-axis
#'   range (default 0.01).
#' @return Called for its side effect (a base graphics plot). Returns \code{NULL} invisibly.
#' @export
fittedHist <- function(hists,trim=0.01) {
  L  <- length(hists$mx)
  if (L == 0)
    return(NULL)
  par(mfrow=c(2,1))
  xlim <- quantile(hists$mx, c(trim/2, 1-trim/2))
  brks <- max(min(80,floor(L/100)), 40)
  par(cex.main=1.2)
  hist(hists$mx,breaks=brks,freq=F, col="wheat", border="white",
       main=sprintf("mean(%s) - mean(%s)",trim(substr(hists$trt,1,20)),
                    trim(substr(hists$base,1,20))), xlab="m1-m0")
  xlim <- quantile(hists$vx, c(trim/2, 1-trim/2))
  brks <- max(min(80,floor(L/100)), 40)
  hist(hists$vx,breaks=brks,freq=F, col="wheat", border="white",
       main=sprintf("log[var(%s)] - log[var(%s)]",
                    trim(substr(hists$trt,1,20)),
                    trim(substr(hists$base,1,20))),xlab="log(V1/V0)")
}

#' Plot fitted differential-expression and differential-variation mixtures.
#' @param x A list with \code{fittedMean} and \code{fittedVar}, as returned by \code{runModel()}.
#' @param gofM Goodness-of-fit statistic for the mean (expression) mixture.
#' @param gofV Goodness-of-fit statistic for the variance mixture.
#' @param ttl Unused title placeholder (kept for interface compatibility).
#' @param xlab Unused x-axis label placeholder (kept for interface compatibility).
#' @param trim Fraction of extreme values trimmed from the histogram x-axis range.
#' @param mixturemodel Either \code{"N3"} or \code{"L2N"}.
#' @return Called for its side effect (a base graphics plot). Returns \code{NULL} invisibly.
#' @export
plotVarMeanFit <- function(x, gofM, gofV, ttl="", xlab="x",
                           trim=0.01, mixturemodel="N3") {
  par(mfrow=c(2,1))
  plotMixture(x$fittedMean,gofM,trim=trim, ttl="Differential Expression",
              mixturemodel = mixturemodel,xlab=expression('dE'['v']))
  plotMixture(x$fittedVar,gofV,trim=trim, ttl="Differential Variation",
              mixturemodel = mixturemodel,xlab="log(V1/V0)")
}

# Plot the histogram of the data and the mixture distribution (internal
# helper used by plotVarMeanFit; not useful standalone since it needs an
# EM() fit object).
plotMixture <- function(fit.em, gof, ttl="", xlab="x", trim=0.01,
                        mixturemodel="N3") {
  xlim <- quantile(fit.em$x, c(trim/2, 1-trim/2))
  brks <- max(min(80,floor(length(fit.em$x)/100)), 40)
  hist(fit.em$x,freq=FALSE,breaks=brks ,
       main=sprintf("%s\nrMSE %2.2f",ttl, gof),
       xlim=xlim,xlab=xlab, border="white", col="wheat")
  xs <- seq(min(fit.em$x),max(fit.em$x),length=1000)
  p0 <- mean(fit.em$b0)
  p1 <- mean(fit.em$b1)
  p2 <- mean(fit.em$b2)
  lines(xs,  p0*dnorm(xs,  fit.em$theta, fit.em$tau), col=2, lwd=2)
  if (mixturemodel == "L2N") {
    lines(xs,  p1*dlnorm(xs, fit.em$mu1,   fit.em$s1),  col=3, lwd=2)
    lines(-xs, p2*dlnorm(xs, fit.em$mu2,   fit.em$s2),  col=3, lwd=2)
    mxfit <- p0*dnorm(xs,fit.em$theta, fit.em$tau) +
      p1*dlnorm(xs, fit.em$mu1, fit.em$s1) +
      p2*dlnorm(-xs, fit.em$mu2, fit.em$s2)
    lines(xs, mxfit, lwd=3, col=4, lty=2)
  } else {
    lines(xs,  p1*dnorm(xs, fit.em$mu1,   fit.em$s1),  col=3, lwd=2)
    lines(-xs, p2*dnorm(xs, fit.em$mu2,   fit.em$s2),  col=3, lwd=2)
    mxfit <- p0*dnorm(xs,fit.em$theta, fit.em$tau) +
      p1*dnorm(xs, fit.em$mu1, fit.em$s1) +
      p2*dnorm(-xs, fit.em$mu2, fit.em$s2)
    lines(xs, mxfit, lwd=3, col=4, lty=2)
  }
}

#' Plot the fitted two-component (null/non-null) limma mixture.
#' @param x Numeric vector of moderated statistics (e.g. limma coefficients).
#' @param sd0 Standard deviation of the null component.
#' @param sd1 Standard deviation of the non-null component.
#' @param p0 Estimated proportion of null features.
#' @param gof Goodness-of-fit statistic, as from \code{GoodnessOfFitLimma()}.
#' @param ttl Plot title.
#' @param xlab X-axis label (default \code{"dE"}).
#' @param trim Fraction of extreme values trimmed from the histogram x-axis range.
#' @return Called for its side effect (a base graphics plot). Returns \code{NULL} invisibly.
#' @export
plotMixtureLimma <- function(x, sd0, sd1, p0, gof, ttl="",
                             xlab="dE", trim=0.01) {
  par(mfrow=c(2,1))
  xlim <- quantile(x, c(trim/2, 1-trim/2))
  brks <- min(80,floor(length(x)/100))
  xs <- seq(min(x),max(x),length=1000)
  ynull <- p0*dnorm(xs,0,sd0)
  ynonnull <- (1-p0)*dnorm(xs,0,sd1)
  hist(x,freq=FALSE,breaks=brks ,
       main=sprintf("%s\nrMSE %2.2f",ttl, gof),
       xlim=xlim, ylim=c(0,max(ynull+ynonnull)*1.05),
       xlab=xlab, border="white", col="wheat")
  lines(xs,  ynull, col=2, lwd=2)
  lines(xs,  (1-p0)*ynonnull, col=3, lwd=2)
  lines(xs, ynull+ynonnull, lwd=3, col=4, lty=2)
}

#' Plot -log10(p-value) vs. feature index, plus a p-value histogram.
#' @param p A matrix of p-values, one column per set of tests.
#' @param ttl Character vector of titles, one per column of \code{p}.
#' @return Called for its side effect (a base graphics plot). Returns \code{NULL} invisibly.
#' @export
pvaluesPlot <- function(p, ttl) {
  par(mfrow=c(2,2))
  for (i in 1:ncol(p)) {
    cexs <- rep(0.5, length(p[,i]))
    cexs[which(p[,i] < 0.05)] <- 0.6
    cexs[which(p[,i] < 0.01)] <- 0.7
    cexs[which(p[,i] < 0.001)] <- 0.8
    # p can be 0, so in order to see the smallest p-values we'll
    # convert 0 to something poitive but smaller than non-0 values
    ps <- p[,i]
    if (min(ps) == 0) {
      minp <- min(ps[which(ps > 0)])
      ps[which(ps == 0)] <- minp/2
    }
    plot(-log10(ps),cex=cexs,col="dodgerblue",pch=19,axes=F, xlab="",
         ylab="-log10(p)",main=sprintf("P-values - %s", ttl[i]),
         ylim=c(0, 1.05*max(max(-log10(ps)), -log10(0.05/length(ps)))))
    axis(2)
    abline(h=-log10(0.05/length(ps)), lty=3,col="orange",lwd=4)
    abline(h=-log10(c(0.001,0.01,0.05)), lty=2,col=2,lwd=4)
    hist(ps, breaks=20,border="white", col="lightblue",freq=FALSE,
         main="", xlab="p-value")
  }
}
