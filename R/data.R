#' Daily weather at Sao Paulo (Mirante de Santana), 2006-2025
#'
#' Daily summaries from the automatic weather station A701 of the Brazilian
#' National Institute of Meteorology (INMET), Sao Paulo - Mirante de Santana
#' (23.50 S, 46.62 W, 786 m), from 25 July 2006 to 31 December 2025, with
#' the monthly Multivariate ENSO Index (MEI.v2) attached to each day. Used
#' in the case-study vignette (\code{vignette("case-study", package =
#' "margEVT")}).
#'
#' Hourly records were downloaded and quality-controlled with the
#' \pkg{rmet} package (\code{inmet_get()}, \code{inmet_qc(action =
#' "remove")}) and summarized by local day with \code{inmet_daily()}; days
#' with fewer than 20 valid hours are \code{NA}. The MEI.v2 value of the
#' bimonthly season starting in a month (e.g. December-January for
#' January) is attached to every day of that month. The script is
#' \code{data-raw/sp_mirante.R} in the package sources.
#'
#' @format A data frame with 7100 rows (one per day) and 9 columns:
#' \describe{
#'   \item{date}{Local date (\code{Date}).}
#'   \item{year}{Calendar year.}
#'   \item{precip_mm}{Daily precipitation total (mm).}
#'   \item{temp_max_c}{Daily maximum air temperature (degrees C).}
#'   \item{temp_mean_c}{Daily mean air temperature (degrees C).}
#'   \item{humid_rel_mean_pct}{Daily mean relative humidity (\%).}
#'   \item{pressure_station_mean_hpa}{Daily mean station pressure (hPa).}
#'   \item{wind_gust_max_ms}{Daily maximum wind gust (m/s).}
#'   \item{MEI}{Monthly Multivariate ENSO Index, version 2.}
#' }
#'
#' @source INMET, historical data of automatic stations (portal.inmet.gov.br,
#'   section "Dados Historicos"); NOAA Physical
#'   Sciences Laboratory, Multivariate ENSO Index Version 2,
#'   \url{https://psl.noaa.gov/enso/mei/}.
#'
#' @examples
#' data(sp_mirante)
#' head(sp_mirante)
#' tapply(sp_mirante$precip_mm, sp_mirante$year, max, na.rm = TRUE)
"sp_mirante"
