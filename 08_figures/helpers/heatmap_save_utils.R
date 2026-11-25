# heatmap_save_utils.R
# One saver for every ComplexHeatmap gene-level panel in figures 2 to 5.
#
# ComplexHeatmap draws at its natural size and centres the result in the
# device, so any device larger than the heatmap becomes white margin. hm_save()
# draws once to a throwaway device, asks ComplexHeatmap how big the result is,
# then opens the real device at that size. Nothing is guessed.
#
# Usage, replacing the pdf()/png() blocks:
#   hm_save(ht, "fig2_E_heatmap_D2_MSN", dirs = c(FIG2_OUTPUT, FIG_MANU_MAIN),
#           draw_args = list(column_title = "D2 MSN markers",
#                            heatmap_legend_side = "right"))
#
# Packages. grid and ComplexHeatmap are attached by the figure scripts. Every
# call here is namespace-qualified. ComplexHeatmap:::width and :::height are
# unexported internals, the documented route in the ComplexHeatmap reference
# book, so the ComplexHeatmap version is pinned in the README.

if (!exists("BASE_DIR")) stop("Source config.R before this helper.")

#' Measure the true drawn size of a Heatmap or HeatmapList, in inches.
#'
#' Draws to a null device so nothing is displayed, then reads the size back.
#' A measurement that fails or returns a nonsense size stops, because a panel
#' drawn on a guessed canvas would reach the manuscript folder.
hm_measure <- function(ht, draw_args = list()) {
  grDevices::pdf(NULL)
  on.exit({ if (grDevices::dev.cur() > 1) grDevices::dev.off() }, add = TRUE)
  drawn <- do.call(ComplexHeatmap::draw, c(list(ht), draw_args))
  w <- grid::convertWidth(ComplexHeatmap:::width(drawn),  "inch", valueOnly = TRUE)
  h <- grid::convertHeight(ComplexHeatmap:::height(drawn), "inch", valueOnly = TRUE)
  size <- c(w, h)
  if (!is.numeric(size) || length(size) != 2 || any(!is.finite(size)) || any(size <= 0)) {
    stop("hm_measure(): ComplexHeatmap returned a nonsense drawn size (",
         paste(format(size), collapse = " x "), " in). Check the ComplexHeatmap version.")
  }
  size
}

#' Save a ComplexHeatmap at its true size, as pdf and png, into one or more folders.
#'
#' @param ht a Heatmap or HeatmapList.
#' @param base_name file name without extension.
#' @param dirs one or more output folders.
#' @param draw_args list passed to ComplexHeatmap::draw(), for example
#'   list(column_title = "...", heatmap_legend_side = "right").
#' @param pad_w,pad_h inches added to the measured size. Small positive values
#'   give a little breathing room without reintroducing the old margins.
#' @param width,height override the measurement entirely when you want a fixed size,
#'   for example to match two panels that sit side by side.
#' @param min_w,min_h floors, kept small on purpose.
#' @param fallback kept so that existing calls parse. The measurement no longer
#'   falls back to a guessed size, it stops.
#' @return named numeric of the size used, invisibly.
hm_save <- function(ht, base_name, dirs,
                    draw_args = list(),
                    pad_w = 0.10, pad_h = 0.10,
                    width = NULL, height = NULL,
                    min_w = 1.5, min_h = 1.5,
                    dpi = 300, fallback = c(4, 6), verbose = TRUE) {

  if (is.null(ht)) {
    stop("hm_save(): nothing to save for '", base_name, "', the heatmap is NULL")
  }

  measured <- hm_measure(ht, draw_args)

  # Title-width floor. ComplexHeatmap measures the heatmap body plus its
  # annotations. An over-wide column_title is not part of that measurement, so
  # a long title is clipped at both ends when the device is opened at the
  # measured width. Estimate what the title needs and raise the minimum width
  # to match. The character-width ratios are the same estimate dothm_dims()
  # uses for row labels.
  ttl <- draw_args$column_title
  if (!is.null(ttl) && length(ttl) == 1L && nzchar(ttl)) {
    ttl_fs   <- if (!is.null(draw_args$column_title_gp$fontsize))
                  draw_args$column_title_gp$fontsize else 12
    ttl_bold <- identical(draw_args$column_title_gp$fontface, "bold")
    ttl_w    <- nchar(ttl) * ttl_fs * (if (ttl_bold) 0.62 else 0.55) / 72 + 0.20
    if (ttl_w > min_w) {
      if (verbose && ttl_w > measured[1] + pad_w) {
        message(sprintf("  %-46s title needs %.2f in, widening from %.2f",
                        base_name, ttl_w, measured[1] + pad_w))
      }
      min_w <- ttl_w
    }
  }

  w <- if (!is.null(width))  width  else max(min_w, measured[1] + pad_w)
  h <- if (!is.null(height)) height else max(min_h, measured[2] + pad_h)

  if (verbose) {
    message(sprintf("  %-46s measured %.2f x %.2f in -> saved %.2f x %.2f%s",
                    base_name, measured[1], measured[2], w, h,
                    if (!is.null(width) || !is.null(height)) "  (manual)" else ""))
  }

  for (d in dirs) {
    if (is.null(d) || is.na(d)) {
      stop("hm_save(): an output folder for '", base_name, "' is NULL or NA")
    }
    dir.create(d, showWarnings = FALSE, recursive = TRUE)

    grDevices::pdf(file.path(d, paste0(base_name, ".pdf")), width = w, height = h)
    do.call(ComplexHeatmap::draw, c(list(ht), draw_args))
    grDevices::dev.off()

    grDevices::png(file.path(d, paste0(base_name, ".png")),
                   width = w, height = h, units = "in", res = dpi)
    do.call(ComplexHeatmap::draw, c(list(ht), draw_args))
    grDevices::dev.off()
  }
  invisible(c(width = w, height = h))
}
