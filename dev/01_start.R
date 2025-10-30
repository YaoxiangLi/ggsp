# ########################################
# #### CURRENT FILE: ON START SCRIPT #####
# ########################################

## Fill the DESCRIPTION ----
## Add meta data about your application and set some default {golem} options
##
## /!\ Note: if you want to change the name of your app during development,
## either re-run this function, call golem::set_golem_name(), or don't forget
## to change the name in the app_sys() function in app_config.R /!\
##
golem::fill_desc(
  pkg_name        = "ggsp",                                                     # The name of the golem package (no underscores)
  pkg_title       = "Interactive Spatial Transcriptomics Toolkit",               # One-line, Title Case
  pkg_description = "A Shiny-based toolkit for interactive visualization of spatial transcriptomics data, starting with 10x Genomics Visium support and extensible to other platforms.",
  authors = person(
    given = "Yaoxiang",
    family = "Li",
    email = "liyaoxiang@outlook.com",
    role = c("aut", "cre") # Your role (here author/creator)
  ),
  repo_url    = "https://github.com/yaoxiangli/ggsp",
  pkg_version = "0.1.0",                                                    # Starting development version
  set_options = TRUE                                                             # Set {golem} options
)

## Install the required dev dependencies ----
golem::install_dev_deps()

usethis::use_package("dplyr")
usethis::use_package("tidyr")

usethis::use_package("stringr")
usethis::use_package("ggplot2")
usethis::use_package("patchwork")
usethis::use_package("cowplot")
usethis::use_package("RColorBrewer")
usethis::use_package("cli")
usethis::use_package("scales")
usethis::use_package("patchwork")
usethis::use_package("tibble")

## Create Common Files ----
## See ?usethis for more information
usethis::use_mit_license("Yaoxiang Li")                                          # LICENSE
golem::use_readme_rmd(open = FALSE)                                             # README.Rmd
devtools::build_readme()                                                         # Update README.md
usethis::use_code_of_conduct(contact = "Yaoxiang Li")                            # CODE_OF_CONDUCT.md
usethis::use_lifecycle_badge("Experimental")                                     # Lifecycle badge
usethis::use_news_md(open = FALSE)                                               # NEWS.md

## Init Testing Infrastructure ----
## Create a template for tests
golem::use_recommended_tests()

## Favicon ----
# You can provide your own favicon in inst/app/www/favicon.ico
golem::use_favicon() # default golem icon
# golem::remove_favicon() # to remove

## Add helper functions ----
golem::use_utils_ui(with_test = TRUE)
golem::use_utils_server(with_test = TRUE)

## Use git ----
usethis::use_git()
usethis::use_git_remote(
  name = "origin",
  url  = "https://github.com/yaoxiangli/ggsp.git"
)

# You're now set! ----
# Next: edit dev/02_dev.R to track your ongoing development tasks
rstudioapi::navigateToFile("dev/02_dev.R")
