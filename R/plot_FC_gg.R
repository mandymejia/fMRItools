#' Plot FC with ggplot2
#'
#' Plot a FC matrix.
#'
#' @param mat The FC matrix
#' @param colFUN A \code{scale_fill} function. If \code{NULL}, use a red-blue
#'  diverging palette if there are negative values in \code{mat}, and viridis'
#'  inferno sequential palette otherwise.
#' @param title The plot title. Default: \code{"FC Matrix"}.
#' @param legTitle The legend title. Default: \code{""}.
#' @param group_divs,group_cols Split the FC matrix into groups of contiguous
#'  rows/columns? Use \code{group_divs} to indicate the index of the first
#'  element in each group. For example, if the groups are 1-8, 9-15, and 16 to
#'  25, set \code{group_divs=c(1, 9, 16)}. Groups will be indicated by a color
#'  bar along the left and top sides of the plot. Use \code{group_cols} to
#'  change the colors. By default, \code{group_divs} is \code{NULL} (no groups).
#' @param labs Labels to place along the x- and y-axes. Default: \code{NULL}
#'  (no labels). If \code{is.null(group_divs)}, this should be a character
#'  vector labeling each row of \code{mat}. If \code{!is.null(group_divs)},
#'  this may alternatively be a character vector labeling each group.
#' @param uppertri_means Use the upper right triangle of the plot to show the
#'  mean FC of each pair of groups indicated by \code{group_divs}? Each cell
#'  above the diagonal is replaced with the mean of the block of the FC matrix
#'  for its pair of groups (or for a pair of locations in the same group, the
#'  mean of that group's block, excluding the diagonal). The lower left
#'  triangle shows the original values. Default: \code{TRUE}. Has no effect if
#'  \code{group_divs} is \code{NULL}.
#' @param divColor Color of group dividers and outline of the FC matrix.
#'  Default: \code{"black"}.
#' @param lim Length-two numeric vector indicating the limits for the color bar.
#'  Values beyond \code{lim} will be clipped. If \code{NULL}, the
#'  limits will be set based on the largest magnitude value in \code{mat} (no
#'  clipping). If length-one, the left limit will be 0 if there are no
#'  negative values, or \code{-lim} if there are. Default: \code{.5}.
#' @param diagVal On-diagonal values will be set to this value.
#'  (\code{uppertri_means} are calculated before \code{diagVal} is used.)
#' @param labs_margin_y,labs_margin_x Margin value for labels. For the y-axis,
#'  a value of \code{NULL} (default) will set the margin value adaptively
#'  depending on the size of the FC matrix such that the labels are almost flush
#'  with the y-axis. The default for the x-axis is \code{0}, which also results
#'  in labels almost flush with the x-axis.
#'
#' @return The plot, a \code{"ggplot"} object. The \code{ggplot2} and
#'  \code{ggcorrplot} packages are required.
#' @export
plot_FC_gg <- function(
  mat,
  colFUN=NULL,
  title="FC Matrix", legTitle="",
  group_divs=NULL, group_cols=RColorBrewer::brewer.pal(8, "Set2"),
  labs=NULL, uppertri_means=TRUE, divColor="black", lim=.5, diagVal=1,
  labs_margin_y=NULL, labs_margin_x=0
  ){

  if (!requireNamespace("RColorBrewer", quietly = TRUE)) {
    stop("Package \"RColorBrewer\" needed for FC plot. Please install it", call. = FALSE)
  }
  if (!requireNamespace("scales", quietly = TRUE)) {
    stop("Package \"scales\" needed for FC plot. Please install it", call. = FALSE)
  }
  if (!requireNamespace("ggcorrplot", quietly = TRUE)) {
    stop("Package \"ggcorrplot\" needed for FC plot. Please install it", call. = FALSE)
  }
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("Package \"ggplot2\" needed for FC plot. Please install it", call. = FALSE)
  }

  nD <- nrow(mat)
  stopifnot(nD==ncol(mat))

  dw <- .004 * nD

  use_groups <- !is.null(group_divs)
  if (use_groups) {
    stopifnot(all(diff(group_divs) > 0))
    stopifnot(group_divs[1] > 0)
    if (group_divs[1] != 1) { group_divs <- c(1, group_divs) }
    stopifnot(group_divs[length(group_divs)] < nD+2)
    if (group_divs[length(group_divs)] != nD+1) { group_divs <- c(group_divs, nD+1) }
    group_divs2 <- group_divs[-c(1, length(group_divs))] # interior dividers
    gg_pdv <- data.frame(xmin=group_divs2-.5-(dw/2), xmax=group_divs2-.5+(dw/2))
    gg_pdv$Var1 <- gg_pdv$Var2 <- rep(0, nrow(gg_pdv))
    gdiv_cols <- as.numeric(cut(seq(nD)+1, c(-Inf, group_divs2, Inf)))
    # Recycle the colors if there are more groups than colors.
    group_cols <- rep_len(group_cols, length(group_divs)-1)
  }

  # Take network-network means in upper tri
  # `mat[i,j]` is drawn at `x = i` and `y = nD + 1 - j` (first row at the top
  #   left), so the triangle at the upper right of the plot is `i > j`.
  if (uppertri_means && use_groups) {
    nG <- length(group_divs) - 1
    mat_offdiag <- mat
    diag(mat_offdiag) <- NA # the diagonal is not FC: exclude it from the means.
    mat2 <- mat
    for (jj in seq(nG)) {
      rows_jj <- seq(group_divs[jj], group_divs[jj+1]-1)
      for (kk in seq(nG)) {
        cols_kk <- seq(group_divs[kk], group_divs[kk+1]-1)
        mat2[rows_jj, cols_kk] <- mean(mat_offdiag[rows_jj, cols_kk], na.rm=TRUE)
      }
    }
    mat[lower.tri(mat)] <- mat2[lower.tri(mat2)]
  }

  if (!is.null(diagVal)) { diag(mat) <- diagVal }

  # Limits
  if (!is.null(lim)) {
    if (length(lim)==1) { lim <- c(if(min(mat, na.rm=TRUE)>=0) {0} else {-lim}, lim) }
    stopifnot(length(lim)==2)
  } else {
    lim <- max(abs(c(mat[upper.tri(mat)], mat[lower.tri(mat)])), na.rm=TRUE)
    lim <- c(if(min(mat, na.rm=TRUE)>=0) {0} else {-lim}, lim)
  }
  #mat[] <- pmax(lim[1], pmin(lim[2], mat)) # scales::squish instead

  if (is.null(colFUN)) {
    use_seq <- lim[1] >= 0
    if (use_seq) {
      if (!requireNamespace("viridis", quietly = TRUE)) {
        stop("Package \"viridis\" needed for sequential FC plot. Please install it", call. = FALSE)
      }
    }
    colFUN <- if (use_seq) {
      function(limits=c(0,.5), ...){
        viridis::scale_fill_viridis(
          option="inferno", limits=limits, direction=1, ...)
      }
    } else {
      function(limits=c(-.5, .5), ...) {
        ggplot2::scale_fill_gradientn(
          colours=c(
            "#1a319c", "#1373eb", "#43e0e3",
            "#fcfff2",
            "#ffb8bc", "#e01428", "#7a001b"),
          limits=limits,
          values=c(0, .1, .25, .5, .75, .9, 1),
          ...
        )
      }
    }
  }

  lim_expand <- ifelse(use_groups, nD*.1, 0)

  # Handle labs
  if (is.null(labs)) {
    breaks <- NULL
  } else if (use_groups && length(labs)==length(group_divs)-1) {
    breaks <- group_divs[seq(length(group_divs)-1)]
  } else if (length(labs)==nD) {
    breaks <- seq(nD)
  } else {
    stop("`labs` length should match the number of rows or groups in the FC matrix.")
  }

  mat <- mat[,rev(seq(ncol(mat)))] # couldn't see how to rev y-axis w/ coord_equal also happening

  plt <- ggcorrplot::ggcorrplot(mat, outline.color = "#00000000", title=title, digits=12)
  plt$scales$scales <- list() # stops warning about replacing scales
  plt$coordinates$default <- TRUE # stops warning about replacing coordinates

  if (is.null(labs_margin_y)) {
    #  2x2 it's -50, 10x10 it's -20, 20x20 it's -10, 50x50 it's -5, 100x100 it's 0
    labs_margin_y <- if (nD >= 100) {
      0
    } else if (nD >= 50) {
      -5 + (nD-50)/10
    } else if (nD >= 20) {
      -10 + (nD-20)/6
    } else if (nD >= 10) {
      -20 + (nD-10)
    } else {
      -50 + (nD-2)*30/8
    }
    # cat('`labs_margin_y` is set to', round(labs_margin_y, digits=3), '\n')
  }

  plt <- plt +
    ggplot2::scale_x_continuous(breaks=breaks, labels=labs) +
    ggplot2::scale_y_continuous(breaks=rev(nD-breaks+1), labels=rev(labs)) +
    ggplot2::coord_equal(
      xlim=.5+c(-1-lim_expand-dw, nD+dw),
      ylim=.5+c(-dw, nD+1+lim_expand+dw),
      expand=FALSE) +
    colFUN(
      c(lim[1], lim[2]), guide=ggplot2::guide_colorbar(ticks.colour = divColor, ticks.linewidth = 1),
      labels = function(x){sub("^(-?)0\\.", "\\1.", x)}, na.value="red", oob = scales::squish
    ) +
    ggplot2::labs(fill=legTitle) + 
    ggplot2::theme(
      plot.title = ggplot2::element_text(face = "bold", hjust = 0.5),
      panel.grid.major = ggplot2::element_blank(),
      panel.grid.minor = ggplot2::element_blank(),
      axis.text.y.left = ggplot2::element_text(margin=ggplot2::margin(r=labs_margin_y)),
      axis.text.x.bottom = ggplot2::element_text(angle=45, margin=ggplot2::margin(t=labs_margin_x)),
      #axis.ticks.y.left=ggplot2::element_blank(), # doesn't work, nor w/o the "left", in this line + below.
      #axis.ticks.length.y.left = ggplot2::unit(0, "pt"),
      legend.position = "right"#, legend.text.align = 1
    ) +
    # ggplot2::annotate( # [NOTE] Damon removed this because it didn't seem to align with the diagonal.
    #   "raster", x=seq(nD), y=rev(seq(nD)), fill=divColor
    # ) +
    # four edges
    ggplot2::annotate("rect", xmin=.5-dw, xmax=.5,       ymin=.5-dw,            ymax=.5+nD+lim_expand+dw, fill=divColor) +
    ggplot2::annotate("rect", xmin=.5+nD, xmax=.5+nD+dw, ymin=.5-dw,            ymax=.5+nD+lim_expand+dw, fill=divColor) +
    ggplot2::annotate("rect", ymin=.5-dw, ymax=.5,       xmin=.5-lim_expand-dw, xmax=.5+nD+dw,            fill=divColor) +
    ggplot2::annotate("rect", ymin=.5+nD, ymax=.5+nD+dw, xmin=.5-lim_expand-dw, xmax=.5+nD+dw,            fill=divColor)

  if (use_groups) {
    # brain region label color bar
    plt <- plt + ggplot2::annotate(
      "rect", xmin=.5-lim_expand-dw, xmax=.5, ymin=.5+nD-seq(nD), ymax=.5+nD-seq(nD)+1,
      fill=group_cols[gdiv_cols]
    ) + ggplot2::annotate(
      "rect", ymin=.5+nD, ymax=.5+nD+lim_expand+dw, xmin=seq(nD)-.5, xmax=seq(nD)+.5,
      fill=group_cols[gdiv_cols]
    )
    xmin <- xmax <- NULL # to avoid missing var warnings in R package dev checks
    plt <- plt +
      # dividers
      ggplot2::geom_rect(data=gg_pdv, ggplot2::aes(xmin=xmin, xmax=xmax, ymin=0, ymax=.5+nD+lim_expand+dw), fill=divColor) +
      ggplot2::geom_rect(data=gg_pdv, ggplot2::aes(ymin=nD+1-xmin, ymax=nD+1-xmax, xmin=.5-lim_expand-dw, xmax=.5+nD), fill=divColor) +
      # separate brain region label color bar
      ggplot2::annotate("rect", ymin=.5-dw, ymax=.5+nD+lim_expand+dw, xmin=.5-dw-.3, xmax=.5, fill="white") +
      ggplot2::annotate("rect", ymin=nD+.5, ymax=nD+.5+dw+.3, xmin=-.5-dw, xmax=.5+nD+dw, fill="white")
  }

  plt
}