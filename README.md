# Feeding frequency and the rhythm of asexual reproduction in *Cylista elegans*

Reproducible analysis and figures for the *Cylista elegans* feeding-frequency experiment (Wells & Harris).

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.21342761.svg)](https://doi.org/10.5281/zenodo.21342761)

## Contents
- `analysis.qmd`: the statistical analysis, which reads `data/clean/` and reports every result. Render with `quarto render analysis.qmd`.
- `make_figures.R`: the six publication figures, written to `figures/`. Run with `Rscript make_figures.R`.
- `data/clean/`: the six tidy datasets.

## Data
The experimental unit is the container (5 polyps; 10 containers per feeding schedule). Feeding schedules are Daily, Every Second (every 2nd day), Every Fourth (every 4th day), and Unfed. Key columns: `pdsa` = pedal-disk surface area (mm2, the ellipse area (pi/4) x Dmax x Dperp); `count` = pedal lacerates produced in the preceding 24 h; `n_alive` = surviving polyps in a container (0-5); `day` = experiment day; `treatment` / `trial1_trt` / `trial2_trt` = feeding schedule(s).

## Software
R 4.6.1 with tidyverse 2.0.0, glmmTMB 1.1.14, emmeans 2.0.3, survival 3.8-6, ggplot2 4.0.3, and multcompView 0.1.11 (figure letters). Rendering `analysis.qmd` takes several minutes because of the bootstrap refits.

## Cite
Wells, C.D., Harris, L.G., 2026. Data and code for "Feeding frequency sets the rhythm of asexual reproduction in the sea anemone *Cylista elegans*." Zenodo. https://doi.org/10.5281/zenodo.21342761

This DOI always resolves to the latest version; version 1.0.0 (https://doi.org/10.5281/zenodo.21342762) matches the manuscript as first submitted, and version 1.1.0 matches the revised manuscript.

## License
Code is released under the MIT License; the data under CC-BY-4.0. See `LICENSE`.
