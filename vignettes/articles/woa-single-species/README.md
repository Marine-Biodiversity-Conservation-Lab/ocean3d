# Figures for the WOA single-species article

`depth-animation.gif` and `three-panel.png` are Figures 1 and 2 of
`../woa-environmental-extraction-single-species.Rmd`. They were made by running
the article's code on the real data on 28 December 2026:

- **Temperature:** WOA 2023 annual mean, 0.25° (`woa23_decav_t00_04.nc`)
- **Seafloor depth:** GEBCO 2026 sub-ice grid (`GEBCO_2026_sub_ice.nc`)
- **Range polygon:** IUCN Red List version 2026-2, a GeoPackage
  (`spatial_data.gpkg`) of the class Chondrichthyes, requested with the
  advanced search on the Red List website and downloaded in December 2026. The file doesn't name
  its release. The *Orectolobus halei* polygon was compiled in 2025
  (`yrcompiled`).
- **Depth limits:** 0 to 195 m, from the IUCN Red List API

## Updating them

Run the article with the new data files. If only the range polygons change, the
only line to edit before the run is `iucn_file` in Setup. Then update:

1. **Figures.** Copy `figures/single_species_depth_animation.gif` here as
   `depth-animation.gif`, and `figures/single_species_three_panel.png` as
   `three-panel.png`, scaled down to 1200 pixels wide.
2. **Printed output in the article.** The depth limits (Step 1), `temp_summary`
   and `temp_by_depth` (Step 5), and `panel_depths` (Figure 2).
3. **Numbers in the text.**
   - Overview: the mean, minimum and maximum.
   - Step 1, if the depth limits change: the limits in the text and in the
     lines for entering them by hand.
   - Summary: the mean, minimum and maximum; the surface and 200 m means and
     cell counts; where the warmest water is; the surface mean in the cells
     that reach the deepest level; and how many of those cells have their centre
     inside the range polygon. The article's code doesn't print those last two
     numbers. To get them, run this after Step 5:

     ```r
     values <- terra::values(masked)
     deepest <- match(max(temp_by_depth$depth), depths(masked))
     shared <- !is.na(values[, deepest])
     area <- terra::values(terra::cellSize(masked[[1]]))
     weighted.mean(values[shared, 1], area[shared])
     centre_inside <- terra::rasterize(terra::vect(sp_range), study_grid)
     sum(shared & !is.na(terra::values(centre_inside)))
     ```
4. **Dates and sources.** The run date in "Get the data" and at the top of this
   file. In "Data sources", the range file's release and download date, the year
   the polygon was compiled, and the date the API was accessed. Change the
   list at the top of this file to match.
