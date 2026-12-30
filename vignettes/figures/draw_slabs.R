# Draws the slab of water each depth level stands for in one grid cell, beside
# a depth range. Used by depth-levels.Rmd and ocean3d.Rmd.
#
# levels: the depth levels, in metres.
# top, bottom: the edges of each level's slab.
# counts: TRUE for each level that counts as inside the depth range.
# range: the top and bottom of the depth range.
# deepest: the bottom of the drawing, to give several drawings the same scale.
# sep: what separates a slab's depths from "counts" or "doesn't count".
draw_slabs <- function(levels, top, bottom, counts, range, title = "",
                       deepest = max(bottom, range), sep = ": ") {
  plot(NULL, xlim = c(0, 1.6), ylim = c(deepest, 0),
       axes = FALSE, xlab = "", ylab = "Depth level (m)", main = title)
  axis(2, at = levels, las = 1)

  # The slabs: blue if the level counts, and white if it doesn't.
  rect(0, bottom, 1, top, col = ifelse(counts, "#b6d5f8", "white"))
  points(rep(0, length(levels)), levels, pch = 19, xpd = NA)
  thick <- bottom > top
  depths <- ifelse(thick, paste0(top, " to ", bottom, " m"), "no thickness")
  label <- paste0(depths, sep, ifelse(counts, "counts", "doesn't count"))
  text(0.5, ((top + bottom) / 2)[thick], label[thick])
  if (any(!thick)) text(0.5, levels[!thick], label[!thick], pos = 1)

  # The depth range: an orange bar, with dashed lines across the slabs.
  rect(1.06, range[2], 1.14, range[1], col = "#f47230", border = NA)
  segments(0, range[range > 0], 1.14, lty = 2, lwd = 2)
  text(1.15, mean(range), pos = 4, xpd = NA,
       paste0("Depth range:\n", range[1], " to ", range[2], " m"))
}
