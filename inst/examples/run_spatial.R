#!/usr/bin/env Rscript
library(ggsp)
library(magrittr)

# 1) read metadata
meta <- read_spatial_meta(
  ct_dir       = "cell_type_deconvolution",
  ns_score_dir = "nutrient_stress_score/score",
  ns_coord_dir = "nutrient_stress_score/coord"
)

# 2) per‐patient combined
plot_per_patient(meta,
                 ref_data      = "Raghavan",
                 deconv_method = "cell2location")

# 3) across‐patients nutrient‐stress
plot_across_nutrient(meta)

# 4) across‐patients deconvolution
plot_across_deconv(meta,
                   ref_data      = "Raghavan",
                   deconv_method = "cell2location")
