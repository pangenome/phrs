# Shared text style of the paper figures, in points on the printed page (Nature: 5-7 pt).
# A figure drawn on a device W inches wide and set at L points wide in paper.tex is printed at
# scale s = L / (72 * W): a size of P page points is then cex = P / (ps * par("cex") * s).
# Usage: source(file.path(script_dir, "fig_style.R")); st_scale(s) once per device, then
# par(mar = st_mar(...)) before plot() and st_axes(...) after plot(..., axes = FALSE).
ST <- c(title = 7, tick = 6, text = 6, small = 5, tick_len = 2, gap = 2.5)  # pt on the page
.st <- new.env()
st_scale <- function(s) assign("s", s, envir = .st)
st_cex <- function(pt) pt / (par("ps") * par("cex") * .st$s)
.lu <- function() par("cin")[2] * par("cex") * par("mex")    # inches per margin line
.pl <- function(pt) pt / (72 * .st$s) / .lu()                  # page points -> margin lines
st_lines <- function(ylabels, xlabels = "0") {                 # label distances in lines
  w <- max(strwidth(ylabels, "inches", cex = st_cex(ST[["tick"]]))) / .lu()
  h <- .pl(1.37 * ST[["tick"]])                                 # label box height, 1.37 em
  t <- .pl(ST[["tick_len"]] + 1.5)                              # tick label distance from axis
  th <- .pl(1.37 * ST[["title"]])                               # title box, 1.37 em
  # x: R puts side-1 text with its baseline 0.8 lines below the given line, so the x labels go on line tx, which puts
  # their digit tops (0.72 em) tick_len + 1.5 pt below the axis as on y; the x title keeps its gap to the labels
  tx <- .pl(ST[["tick_len"]] + 1.5 + 0.72 * ST[["tick"]]) - 0.8
  # the boxes carry ~1 pt of white space more than the y-label widths, so 1 pt less gap
  list(t = t, tx = tx, x = tx + h + .pl(ST[["gap"]] - 1), y = t + w + .pl(ST[["gap"]]), th = th)
}
# margins (lines) that fit horizontal y labels, x labels and both titles, plus top/right in pt
st_mar <- function(ylabels, xlabels = "0", top_pt = 6, right_pt = 6) {
  L <- st_lines(ylabels, xlabels)
  c(L$x + L$th + .pl(2), L$y + L$th + .pl(2), .pl(top_pt), .pl(right_pt))
}
st_axes <- function(xat, yat, xlab, ylab, xlabels = TRUE, ylabels = TRUE, ylabels_w = NULL) {
  L <- st_lines(if (is.null(ylabels_w)) (if (isTRUE(ylabels)) format(yat) else ylabels) else ylabels_w,
                if (isTRUE(xlabels)) format(xat) else xlabels)
  tcl <- -.pl(ST[["tick_len"]]) * .lu() / (par("cin")[2] * par("cex"))   # tcl is in text-line heights
  if (isTRUE(xlabels)) axis(1, at = xat, cex.axis = st_cex(ST[["tick"]]), mgp = c(0, L$tx, 0), tcl = tcl)
  else {                                      # given labels: all drawn (axis() drops close ones)
    axis(1, at = xat, labels = FALSE, tcl = tcl, mgp = c(0, L$tx, 0))
    mtext(xlabels, side = 1, at = xat, line = L$tx, padj = 0, cex = st_cex(ST[["tick"]]) * par("cex"))
  }
  axis(2, at = yat, labels = ylabels, cex.axis = st_cex(ST[["tick"]]), mgp = c(0, L$t, 0), tcl = tcl, las = 1)
  mtext(xlab, side = 1, line = L$x, padj = 0, cex = st_cex(ST[["title"]]) * par("cex"))
  mtext(ylab, side = 2, line = L$y, padj = 0, cex = st_cex(ST[["title"]]) * par("cex"))
}

# Log-contact scatter shared by Fig. 3a and the left panel of Fig. 3c: one dot per PHR pair,
# x = Jaccard similarity, y = length-normalized contact (log, zero at a floor half the smallest
# positive value), linear fit on log10, n and Spearman rho bottom right, note top left.
# Ticks at every decade, labels at every other decade counted from the top.
st_logscatter_labels <- c("0.01", "0.001", "1e-04", "1e-05", "1e-06", "1e-07")
st_logscatter <- function(x, y, col, xlab, ylab, rho, legend_inset = c(0.02, 0.04), note = TRUE) {   # note = FALSE: the caller draws the top-left note
  floor_y <- min(y[y > 0]) / 2; yp <- pmax(y, floor_y)
  plot(x, yp, log = "y", pch = 21, bg = adjustcolor(col, alpha.f = 0.22),
       col = adjustcolor("#1f1f1f", alpha.f = 0.12), lwd = 0.25, cex = st_cex(2.4),
       xlim = c(0, 1), axes = FALSE, xlab = "", ylab = "")
  grid(col = "#e6e6e6", lwd = 0.5); box(lwd = 0.75)
  yd <- seq(ceiling(par("usr")[3]), floor(par("usr")[4]))
  lab <- ifelse((max(yd) - yd) %% 2 == 0,
                vapply(yd, function(d) if (d >= -3) formatC(10^d, format = "f", digits = -d)
                                       else sprintf("1e%03d", d), ""), "")
  st_axes(seq(0, 1, 0.2), 10^yd, xlab, ylab, xlabels = format(seq(0, 1, 0.2), nsmall = 1),
          ylabels = lab, ylabels_w = st_logscatter_labels)
  fit <- lm(log10(yp) ~ x); xs <- seq(min(x), max(x), length.out = 100)
  lines(xs, 10 ^ predict(fit, data.frame(x = xs)), col = "#111111", lwd = 1)
  # legends on an 80% white background: the fit line passes under them (audit 2026-12-18)
  legend("bottomright", inset = legend_inset, bty = "o", bg = adjustcolor("white", 0.8), box.col = NA, cex = st_cex(ST[["text"]]), text.col = "#222222",
         legend = c(sprintf("n = %s PHR pairs", format(length(x), big.mark = ",")),
                    sprintf("Spearman rho = %s", formatC(rho, format = "f", digits = 3))))
  if (note) legend("topleft", legend = "y axis: log scale; 0 shown at floor", bty = "o", bg = adjustcolor("white", 0.8), box.col = NA,
         cex = st_cex(ST[["text"]]), text.font = 3, inset = c(-0.03, -0.01))
  box(lwd = 0.75)                                  # the note background covers part of the frame line
}
# Geometry of that scatter, in inches at print size: square side Q, margins from st_mar.
ST_Q <- 111 / 72                                   # square side, 111 pt
st_logscatter_mar <- function() st_mar(st_logscatter_labels, "0.0")
# margins (lines) and size (inches) of one scatter panel, computed on a null device with
# par(cex = 0.83), the cex every panel of Fig. 3 uses (Fig. 3c gets it from its 2 x 2 layout)
st_logscatter_geom <- function() {
  pdf(NULL, width = 7, height = 7); par(cex = 0.83, family = "sans"); st_scale(1)
  m <- st_logscatter_mar(); lu <- .lu(); dev.off()
  list(mar = m, lu = lu, w = (m[2] + m[4]) * lu + ST_Q, h = (m[1] + m[3]) * lu + ST_Q)
}

# Label positions along one axis: each label as close as possible to its target, neighbours at
# least `sep` apart, all within [lo, hi] (clusters of crowded labels are centred on their targets).
st_spread <- function(target, sep, lo, hi) {
  o <- order(target); t <- target[o]
  cl <- lapply(seq_along(t), function(i) i)                  # clusters of label indices
  pos_of <- function(k) { m <- mean(t[k]); m + (seq_along(k) - (length(k) + 1) / 2) * sep }
  repeat {
    p <- lapply(cl, pos_of); merged <- FALSE
    for (j in seq_len(length(cl) - 1))
      if (min(p[[j + 1]]) - max(p[[j]]) < sep - 1e-9) { cl[[j]] <- c(cl[[j]], cl[[j + 1]]); cl[[j + 1]] <- NULL; merged <- TRUE; break }
    if (!merged) break
  }
  p <- unlist(lapply(cl, pos_of))
  p[1] <- max(p[1], lo); for (i in seq_along(p)[-1]) p[i] <- max(p[i], p[i - 1] + sep)
  p[length(p)] <- min(p[length(p)], hi); for (i in rev(seq_along(p))[-1]) p[i] <- min(p[i], p[i + 1] - sep)
  out <- numeric(length(t)); out[o] <- p; out
}
