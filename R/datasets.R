#' Example panel data
#'
#' A simulated panel in the long format that [gpgrm_data()] expects: 60 respondents
#' answer 4 five-point items in 8 waves at irregular dates between March 2018 and March
#' 2024. About 20% of the person-waves are skipped (`response` is `NA`). The data were
#' simulated from the GP-GRM priors with [simulate_gp_grm()] (script `data-raw/example_panel.R`
#' in the source repository).
#'
#' @format A tibble with 1,920 rows and 5 columns:
#' \describe{
#'   \item{person}{Respondent identifier (`"R001"` ... `"R060"`).}
#'   \item{item}{Item identifier (`"item_1"` ... `"item_4"`).}
#'   \item{wave}{Wave number 1-8.}
#'   \item{date}{Fieldwork date of the wave (`Date`).}
#'   \item{response}{Ordinal response 1-5, `NA` if the wave was skipped.}
#' }
#' @examples
#' head(example_panel)
#' gpgrm_data(example_panel, time = "date")
"example_panel"
