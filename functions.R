### Name: functions.R
### Description: Sources all necessary functions to run analysis pipeline
### Author: CK
### Date created: 30-05-2025

# Source functions -------------------------------------------------------------

source("R/clean_data_ons_ls.R")
source("R/ggplot_functions.R")
source("R/merge_data_ons_pm25_exposure.R")
source("R/clean_data_ons_pm25_exposure.R")
source("R/estimate_inverse_probability_weights.R")
source("R/fit_cox_model.R")
source("R/nonparametric_survival_curve.R")
source("R/get_log_rank_numerator.R")
source("R/get_survival_prob_difference_final_period.R")
source("R/bootstrap_statistic_parallel.R")
source("R/utility_functions.R")
source("R/get_bootstrap_survival_curve_g_formula.R")
source("R/get_bootstrap_survival_curve_continuous_exposure_g_formula.R")
source("R/get_bootstrap_survival_curve_continuous_exposure_g_formula_multi_wave.R")
source("R/make_data_underground_train_multi_wave_ipw.R")
source("R/nonparametric_survival_curve_multi_wave.R")
source("R/get_results_bootstrap_nonparametric_survival_curve.R")
source("R/get_results_bootstrap_nonparametric_survival_curve_multi_wave.R")
#source("R/get_survival_curve_lmtp.R")
#source("R/get_survival_curve_ipw.R")
source("R/get_survival_curve_g_formula.R")
source("R/vendored_utils.R")
source("R/vendored_sl.R")
source("R/vendored_tmle.R")
source("R/vendored_eif.R")
source("R/wave_task.R")
source("R/density_ratios.R")
source("R/outcome_regression.R")
source("R/estimator.R")
source("R/survival_curve.R")
source("R/contrast.R")
#source("R/get_survival_curve_sparse_lmtp.R")

# New files
source("R/new/speedup.R")
source("R/new/get_survival_curve_ipw.R")
source("R/new/get_survival_curve_lmtp.R")
source("R/new/get_survival_curve_sparse_lmtp.R")
