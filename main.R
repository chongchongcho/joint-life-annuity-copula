# ============================================================
# main.R —— 一键全流程（S1—S6，附带 S7 图表）
# 用法：在项目根目录执行  Rscript main.R
# ============================================================

# 允许从任意工作目录调用：以 main.R 所在目录为项目根目录
args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args, value = TRUE)
if (length(file_arg) == 1L) {
  setwd(dirname(normalizePath(sub("^--file=", "", file_arg))))
}

source("R/00_config.R")
for (f in sort(list.files("R", pattern = "^[0-9]{2}_.*\\.R$",
                          full.names = TRUE))) source(f, encoding = "UTF-8")

set.seed(SEED)
for (d in c(DIR_PROCESSED, DIR_OUTPUT, DIR_TABLES, DIR_FIGURES, DIR_LOGS))
  dir.create(d, recursive = TRUE, showWarnings = FALSE)

# 清除上一轮图件，避免已删除或改名的旧图混入交付与复现比对。
# 仅操作项目内 output/figures，不触碰代码、原始数据或其他目录。
old_figures <- list.files(DIR_FIGURES, full.names = TRUE)
if (length(old_figures)) unlink(old_figures)

missing_pkgs <- REQUIRED_PKGS[!vapply(REQUIRED_PKGS, requireNamespace,
                                      logical(1), quietly = TRUE)]
if (length(missing_pkgs)) {
  stop("缺少依赖包：", paste(missing_pkgs, collapse = ", "),
       "（可运行 install.packages(...) 安装；copula 包还需要 gsl）")
}

# ---- S1 数据 ----
mx_df   <- read_hmd_mx()
mx_fit  <- filter_fit_range(mx_df)
dq      <- check_data_quality(mx_fit)
utils::write.csv(dq, file.path(DIR_LOGS, "data_quality_check.csv"), row.names = FALSE)
stopifnot(all(dq$pass))          # 不通过则中止，不允许带病进入建模
write_processed(mx_fit)
mx_fit  <- utils::read.csv(PROCESSED_FILE)   # 后续从落盘文件读取

# ---- S2 LC 拟合与诊断 ----
ages_fit  <- sort(unique(mx_fit$age))
years_fit <- sort(unique(mx_fit$year))
fits <- list()
for (sx in FIT_SEXES)
  fits[[sx]] <- fit_lc(mx_to_matrix(mx_fit, sx), ages = ages_fit, years = years_fit, sex = sx)
saveRDS(fits$female, file.path(DIR_OUTPUT, "fit_lc_female.rds"))
saveRDS(fits$male,   file.path(DIR_OUTPUT, "fit_lc_male.rds"))

# ---- S3 预测与边际生存概率 ----
fcs <- lapply(fits, function(f) forecast_kt(f$k_t))
fc_df <- build_mx_forecast(mx_fit, fits, fcs)
write_table(build_lc_params_table(fits), file.path(DIR_TABLES, "tab_lc_params.csv"))
write_table(build_lc_diag_table(fits),   file.path(DIR_TABLES, "tab_lc_diag.csv"))
write_table(fc_df, file.path(DIR_TABLES, "tab_mx_forecast.csv"))

S_list <- lapply(FIT_SEXES, function(sx)
  cohort_survival(forecast_to_qx_matrix(fc_df, sx)))
names(S_list) <- FIT_SEXES
S_marg_calc <- build_marginal_table(S_list$female, S_list$male)
write_table(S_marg_calc, file.path(DIR_TABLES, "tab_S_marginal.csv"))

# ---- S4 Copula：边际唯一来源为落盘的 tab_S_marginal.csv ----
S_marginal <- read_marginal_table()
copula_params <- build_copula_params(COPULA_MAIN, TAU_GRID)
joint_surv <- build_joint_survival(S_marginal, COPULA_MAIN, TAU_GRID)
write_table(copula_params, file.path(DIR_TABLES, "tab_copula_params.csv"))
write_table(joint_surv,    file.path(DIR_TABLES, "tab_joint_surv.csv"))

# ---- S5 年金现值与偏差 ----
price <- build_price_table(joint_surv, copula_params)
write_table(price, file.path(DIR_TABLES, "tab_price_main.csv"), pct_cols = "B_pct")

# ---- S6 逐年分解与阶段汇总 ----
yearly <- build_yearly_decomp(joint_surv)
stage  <- build_stage_contrib(yearly)
write_table(yearly, file.path(DIR_TABLES, "tab_decomp_yearly.csv"))
write_table(stage,  file.path(DIR_TABLES, "tab_stage_contrib.csv"),
            pct_cols = c("share_pct", "base_share_pct"))

# ---- 图表（S2/S3 图1—图5；S7 图6—图14 附带）----
plot_lc(fits, fcs)
plot_mx_forecast(fc_df)
plot_surv_marginal(S_marginal)
plot_extra(joint_surv, price, yearly, stage, copula_params, S_marginal)

# ---- 核查（C43 先在临时干净副本中重跑并逐字节比对）----
results <- list(mx_fit = mx_fit, dq = dq, fits = fits, fc_df = fc_df,
                S_marginal = S_marginal, copula_params = copula_params,
                joint_surv = joint_surv, price = price, yearly = yearly, stage = stage)
repro <- if (isTRUE(RUN_REPRODUCTION)) {
  verify_reproduction()
} else {
  list(pass = TRUE, actual = "按 RUN_REPRODUCTION=FALSE 跳过（仅供快速调试）",
       files_compared = 0L, mismatches = 0L)
}
results$reproducibility <- repro
checks <- run_all_checks(results)
utils::write.csv(checks, file.path(DIR_LOGS, "check_results.csv"), row.names = FALSE)

# ---- 运行日志 ----
apx <- .raw_info$appendix
log_lines <- c(
  "run_log.txt —— 基于 Lee–Carter 模型与 Copula 相依结构的联合生存年金风险量化（S1—S6）",
  paste0("运行时间：", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
  paste0("R 版本：", R.version.string),
  paste0("随机种子 SEED：", SEED, "（本项目无随机模拟，固定种子仅为可复现保险）"),
  paste0("依赖包版本：", paste(vapply(REQUIRED_PKGS, function(p)
    paste0(p, " ", as.character(utils::packageVersion(p))), ""), collapse = "; ")),
  "",
  "原始数据：",
  paste0("  数据行数（含 110+）：", .raw_info$n_data_rows),
  paste0("  剔除 110+ 后行数：", .raw_info$n_after_drop_open),
  paste0("  剔除 110+ 后 Female 缺失 ", apx$female_missing, "（年龄 ", paste(apx$female_missing_ages, collapse = ","), "）"),
  paste0("  剔除 110+ 后 Male 缺失 ", apx$male_missing, "（年龄 ", paste(apx$male_missing_ages, collapse = ","), "）"),
  paste0("  剔除 110+ 后 Female 零值 ", apx$female_zero, "，Male 零值 ", apx$male_zero),
  "",
  "LC 诊断：",
  vapply(FIT_SEXES, function(sx) sprintf("  %s: 方差解释比例 %.6f, RMSE %.6f, 漂移 c %.6f",
    sx, fits[[sx]]$var_explained, fits[[sx]]$rmse, fcs[[sx]]$drift), ""),
  "",
  sprintf("预测年份：%d—%d（共 %d 个预测年）；定价/生存概率使用 %d—%d（含基准年观测值）",
          min(FORECAST_YEARS), max(FORECAST_YEARS), length(FORECAST_YEARS),
          BASE_YEAR, BASE_YEAR + HORIZON - 1L),
  "",
  paste0("数据质量检查 A1—A12：", sum(dq$pass), "/", nrow(dq), " 通过"),
  paste0("核查清单：", sum(checks$pass), "/", nrow(checks), " 通过"),
  if (all(checks$pass)) "  全部通过" else paste0("  未通过：", paste(checks$check_id[!checks$pass], collapse = ", ")),
  "",
  "sessionInfo():",
  capture.output(print(utils::sessionInfo()))
)
writeLines(log_lines, file.path(DIR_LOGS, "run_log.txt"), useBytes = TRUE)

print(dq[, c("check_id", "actual", "pass")])
print(checks[, c("check_id", "actual", "pass")])
stopifnot(all(checks$pass))
