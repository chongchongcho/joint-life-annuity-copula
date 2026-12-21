# ============================================================
# 10_checks.R —— 核查清单 C01—C46（方案第 7 节及扩展族核查）
# 说明：C43 的复现结果由 11_reproduction.R 实际运行后写入
# results$reproducibility，本文件不再硬编码通过。
# ============================================================

#' 静态代码核对：去掉注释后检查函数体
.code_of <- function(funs) {
  txt <- unlist(lapply(funs, function(f) deparse(f)))
  txt <- sub("#.*$", "", txt)
  paste(txt, collapse = "\n")
}

#' 执行核查清单 C01—C46，返回 data.frame(check_id, check_desc, expected, actual, pass)
#' @param results main.R 组装的结果列表（含 mx_fit、fits、fc_df、S_marginal、
#'   copula_params、joint_surv、price、yearly、stage、dq、reproducibility）
run_all_checks <- function(results) {
  R <- results
  out <- list()
  add <- function(id, desc, expected, actual, pass)
    out[[length(out) + 1]] <<- .mk_check(id, desc, expected, actual, pass)
  fmt <- function(x, d = 3) formatC(x, format = "g", digits = d)

  # ---------- 7.1 数据层 ----------
  mx <- R$mx_fit
  add("C01", "拟合落盘数据行数（0—100岁）", "10201", nrow(mx), nrow(mx) == 10201L)
  yrs <- sort(unique(mx$year))
  add("C02", "年份完整性", "1921:2021 共 101 年", paste0(min(yrs), ":", max(yrs), " 共 ", length(yrs), " 年"),
      identical(as.integer(yrs), 1921:2021))
  rpy <- as.integer(table(mx$year))
  add("C03", "拟合落盘数据每年年龄行数", "101", paste0("min=", min(rpy), ", max=", max(rpy)), all(rpy == 101L))
  bad <- sum(is.na(mx$mx_female)) + sum(is.na(mx$mx_male)) +
    sum(mx$mx_female == 0, na.rm = TRUE) + sum(mx$mx_male == 0, na.rm = TRUE) +
    sum(mx$mx_female < 0, na.rm = TRUE) + sum(mx$mx_male < 0, na.rm = TRUE)
  add("C04", "0—100 岁内缺失/零值/负值", "全为 0", bad, bad == 0L)
  sub <- mx[mx$age >= ISSUE_AGE & mx$age <= PRICING_AGE_MAX, ]
  add("C05", "45—94 岁单元数", "每性别 5050", nrow(sub), nrow(sub) == 5050L)
  a11 <- R$dq[R$dq$check_id == "A11", ]
  add("C06", "Total 列未被引用", "TRUE", a11$pass, isTRUE(a11$pass))

  # ---------- 7.2 LC 层 ----------
  fits <- R$fits
  sbx <- vapply(fits, function(f) sum(f$b_x), numeric(1))
  add("C07", "sum_x b_x = 1（男女）", "容差 1e-10",
      paste(sprintf("%s=%.16f", names(sbx), sbx), collapse = "; "), all(abs(sbx - 1) < TOLERANCE))
  skt <- vapply(fits, function(f) sum(f$k_t), numeric(1))
  add("C08", "sum_t k_t = 0（男女）", "容差 1e-10",
      paste(sprintf("%s=%.3e", names(skt), skt), collapse = "; "), all(abs(skt) < TOLERANCE))
  rd <- vapply(fits, function(f) f$rescale_max_abs_diff, numeric(1))
  add("C09", "重标定前后拟合值一致", "最大绝对差 < 1e-10",
      paste(sprintf("%s=%.3e", names(rd), rd), collapse = "; "), all(rd < TOLERANCE))
  sg <- vapply(fits, function(f) f$k_t[length(f$k_t)] < f$k_t[1], logical(1))
  add("C10", "k_t 符号约定 k_2021 < k_1921", "TRUE（男女）",
      paste(sprintf("%s: %.4f -> %.4f", names(fits),
                    vapply(fits, function(f) f$k_t[1], 0),
                    vapply(fits, function(f) f$k_t[length(f$k_t)], 0)), collapse = "; "), all(sg))
  ve <- vapply(fits, function(f) f$var_explained, numeric(1))
  add("C11", "第一奇异值方差解释比例", "报告数值（通常 > 0.8；< 0.6 需回退）",
      paste(sprintf("%s=%.6f", names(ve), ve), collapse = "; "), all(ve >= 0.6))
  rm_ <- vapply(fits, function(f) f$rmse, numeric(1))
  add("C12", "RMSE（对数死亡率尺度）", "报告数值",
      paste(sprintf("%s=%.6f", names(rm_), rm_), collapse = "; "), all(is.finite(rm_)))
  indep_fit <- length(fits) == 2L && !identical(fits$female$a_x, fits$male$a_x) &&
    identical(sort(names(fits)), c("female", "male")) &&
    fits$female$sex == "female" && fits$male$sex == "male"
  add("C13", "男女分别拟合", "两个独立 fit 对象，未混合",
      paste0("fit 对象：", paste(names(fits), collapse = ", ")), indep_fit)
  fc <- R$fc_df
  fy <- sort(unique(fc$year[fc$source == "forecast"]))
  cov_ok <- identical(as.integer(fy), as.integer(FORECAST_YEARS)) &&
    all(vapply(FIT_SEXES, function(s) sum(fc$sex == s) == length(ISSUE_AGE:PRICING_AGE_MAX) * (length(FORECAST_YEARS) + 1L), logical(1)))
  add("C14", "预测年份覆盖（未来 50 年）",
      sprintf("%d—%d 无缺，%d 年", min(FORECAST_YEARS), max(FORECAST_YEARS),
              length(FORECAST_YEARS)),
      paste0(min(fy), "—", max(fy), "，", length(fy), " 年"), cov_ok)
  q_ok <- all(fc$qx_hat >= 0 & fc$qx_hat <= 1)
  add("C15", "q_hat ∈ [0,1]", "全部满足", sprintf("范围 [%.6f, %.6f]", min(fc$qx_hat), max(fc$qx_hat)), q_ok)

  # ---------- 7.3 边际生存概率层 ----------
  Sm <- R$S_marginal
  s0 <- c(Sm$S_female[Sm$k == 0], Sm$S_male[Sm$k == 0])
  add("C16", "S_g(0) = 1", "精确等于 1", paste(s0, collapse = ", "), all(s0 == 1))
  mono <- all(diff(Sm$S_female) <= 0) && all(diff(Sm$S_male) <= 0)
  add("C17", "S_g(k) 单调不增", "对全部 k 成立", mono, mono)
  rng_ok <- all(Sm$S_female >= 0 & Sm$S_female <= 1 & Sm$S_male >= 0 & Sm$S_male <= 1)
  add("C18", "S_g(k) ∈ [0,1]", "全部满足",
      sprintf("女最小 %.6f，男最小 %.6f", min(Sm$S_female), min(Sm$S_male)), rng_ok)
  s50 <- c(Sm$S_female[Sm$k == HORIZON], Sm$S_male[Sm$k == HORIZON])
  add("C19", "S_g(50) > 0", "TRUE", paste(sprintf("%.6f", s50), collapse = ", "), all(s50 > 0))
  # C20：独立地按对角线重算并与表比较；同时确认按列取值会得到不同结果
  diag_diff <- 0; col_diff <- 0
  for (sx in FIT_SEXES) {
    qm <- forecast_to_qx_matrix(fc, sx)
    Sx <- Sm[[paste0("S_", sx)]]
    for (kk in 1:HORIZON) {
      j <- 0:(kk - 1)
      qd <- vapply(j, function(jj) qm[as.character(ISSUE_AGE + jj), as.character(BASE_YEAR + jj)], 0)
      diag_diff <- max(diag_diff, abs(round(prod(1 - qd), ROUND_DIGITS) - Sx[Sm$k == kk]))
      qc <- qm[as.character(ISSUE_AGE + j), as.character(BASE_YEAR)]
      col_diff <- max(col_diff, abs(round(prod(1 - qc), ROUND_DIGITS) - Sx[Sm$k == kk]))
    }
  }
  code04 <- .code_of(list(cohort_survival))
  code_diag <- grepl("base_year + j", code04, fixed = TRUE) && grepl("issue_age + j", code04, fixed = TRUE)
  add("C20", "队列对角线取值 (x,t)=(45+j, 2021+j)", "对角线重算（舍入到6位后）与落盘表一致，且代码按对角线取值",
      sprintf("对角线重算最大差 %.3e；按列取值与表最大差 %.3e；代码含对角线索引：%s", diag_diff, col_diff, code_diag),
      diag_diff < 10^(-ROUND_DIGITS) && code_diag && col_diff > 1e-6)
  code_dn <- .code_of(list(build_joint_survival, build_price_table, build_yearly_decomp, build_stage_contrib))
  no_recalc <- !grepl("mx|qx|fit_lc|cohort_survival|forecast", code_dn)
  uses_S <- grepl("S_marginal", .code_of(list(build_joint_survival)), fixed = TRUE)
  add("C21", "tab_S_marginal 被下游唯一引用", "05/06/07 无重算",
      sprintf("下游函数不含死亡率/LC/生存重算代码：%s；05 以 S_marginal 为入参：%s；main.R 从落盘 CSV 读回", no_recalc, uses_S),
      no_recalc && uses_S)

  # ---------- 7.4 Copula 层 ----------
  cp <- R$copula_params
  cl <- cp[cp$copula == "clayton", ]
  cl <- cl[order(cl$tau), ]
  dcl <- max(abs(cl$theta - CLAYTON_THETA_EXPECT))
  add("C22", "Clayton 闭式参数与 4.5.3 表一致", "容差 1e-6",
      paste(sprintf("%.6f", cl$theta), collapse = ", "), dcl < 1e-6)
  fr <- cp[cp$copula == "frank", ]
  dfr <- max(abs(fr$tau_check - fr$tau))
  add("C23", "Frank 数值求解精度", "|tau(theta_hat) - tau| < 1e-8",
      sprintf("最大偏差 %.3e；theta = %s", dfr, paste(sprintf("%.6f", fr$theta), collapse = ", ")), dfr < FRANK_ROOT_TOL)
  code05 <- .code_of(list(tau_to_theta, build_joint_survival, survival_copula))
  zero_branch <- grepl("if (tau == 0)", .code_of(list(tau_to_theta)), fixed = TRUE)
  js <- R$joint_surv
  ind <- js[js$copula == "independence", ]
  ind <- ind[order(ind$k), ]
  ind_eq <- max(abs(ind$p_joint - Sm$S_male * Sm$S_female))
  add("C24", "tau = 0 走独立分支", "代码中无代入公式的路径",
      sprintf("tau_to_theta 含 tau==0 独立分支：%s；独立情景 p = S_m*S_f 最大差 %.3e", zero_branch, ind_eq),
      zero_branch && ind_eq < TOLERANCE && all(cp$method[cp$tau == 0] == "independence"))
  cs11 <- vapply(seq_len(nrow(cp)), function(i) {
    fam <- cp$copula[i]; th <- cp$theta[i]
    survival_copula(fam, th, 1, 1)
  }, 0)
  add("C25", "C^S(1,1) = 1", "精确等于 1，无 NaN",
      paste(sprintf("%s/%s:%s", cp$copula, cp$tau, format(cs11)), collapse = "; "),
      all(cs11 == 1) && !any(is.nan(cs11)))
  grid <- seq(0, 1, by = 0.05)
  bnd_ok <- TRUE; bnd_msg <- c()
  for (i in seq_len(nrow(cp))) {
    fam <- cp$copula[i]; th <- cp$theta[i]
    a <- survival_copula(fam, th, 1, grid)   # 应等于 v
    b <- survival_copula(fam, th, grid, 1)   # 应等于 u
    fin <- all(is.finite(a)) && all(is.finite(b))
    dd <- max(abs(a - grid), abs(b - grid))
    bnd_ok <- bnd_ok && fin && dd < TOLERANCE
    bnd_msg <- c(bnd_msg, sprintf("%.1e", dd))
  }
  add("C26", "边界 u=1 或 v=1 返回对应值", "无 NaN/Inf，且 C^S(1,v)=v、C^S(u,1)=u",
      paste0("各情景最大偏差 ", paste(bnd_msg, collapse = ", ")), bnd_ok)
  uu <- Sm$S_male; vv <- Sm$S_female
  pk_diff <- 0
  gg <- expand.grid(u = seq(0.01, 1, by = 0.01), v = seq(0.01, 1, by = 0.01))
  for (i in seq_len(nrow(cp))) {
    fam <- cp$copula[i]; th <- cp$theta[i]
    pk_diff <- max(pk_diff,
      abs(survival_copula(fam, th, uu, vv) - survival_copula_pkg(fam, th, uu, vv)),
      abs(survival_copula(fam, th, gg$u, gg$v) - survival_copula_pkg(fam, th, gg$u, gg$v)))
  }
  add("C27", "手写实现 vs copula 包", "最大绝对差 < 1e-10", sprintf("%.3e", pk_diff), pk_diff < TOLERANCE)
  in01 <- all(js$p_joint >= 0 & js$p_joint <= 1)
  add("C28", "C^S(u,v) ∈ [0,1]", "全部满足",
      sprintf("范围 [%.6f, %.6f]", min(js$p_joint), max(js$p_joint)), in01)
  # C29：在网格上检查对 u、v 单调不减，并检查联合生存曲线本身
  mono_cs <- TRUE
  gu <- seq(0, 1, by = 0.01)
  for (i in seq_len(nrow(cp))) {
    fam <- cp$copula[i]; th <- cp$theta[i]
    for (w in gu) {
      mono_cs <- mono_cs && all(diff(survival_copula(fam, th, gu, rep(w, length(gu)))) >= -TOLERANCE) &&
        all(diff(survival_copula(fam, th, rep(w, length(gu)), gu)) >= -TOLERANCE)
    }
  }
  add("C29", "单调性：C^S 对 u、v 分别单调不减", "全部满足", mono_cs, mono_cs)
  # C30：逐族调用同一尾部相依公式，分别核对普通 Copula 与生存 Copula。
  # 生存变换交换上下尾；因此 Clayton 检查上尾、Gumbel 检查下尾，
  # Frank/Gaussian 检查两尾均为零，不能再套用 Clayton 专属条件。
  td_ok <- TRUE
  for (i in seq_len(nrow(cp))) {
    fam <- cp$copula[i]
    expected_td <- tail_dependence(fam, cp$theta[i])
    observed <- unlist(cp[i, c("lambda_L_C", "lambda_U_C",
                               "lambda_L_CS", "lambda_U_CS")])
    target <- unlist(expected_td)
    td_ok <- td_ok && max(abs(observed - target)) < 1e-10
  }
  num_tail <- c()
  for (i in which(cp$copula != "independence")) {
    fam <- cp$copula[i]; th <- cp$theta[i]
    u_hi <- 1 - 1e-7; u_lo <- 1e-7
    lam_u <- (1 - 2 * u_hi + survival_copula(fam, th, u_hi, u_hi)) / (1 - u_hi)
    lam_l <- survival_copula(fam, th, u_lo, u_lo) / u_lo
    num_tail <- c(num_tail, sprintf("%s/%.1f: L %.6f/%.6f, U %.6f/%.6f",
      fam, cp$tau[i], lam_l, cp$lambda_L_CS[i], lam_u, cp$lambda_U_CS[i]))
    td_ok <- td_ok && all(is.finite(c(lam_l, lam_u))) &&
      lam_l >= 0 && lam_u >= 0
    # 非零尾部在 eps=1e-7 处已足够接近极限，继续做数值交叉验证。
    # 零尾部（尤其高相关 Gaussian）可能收敛极慢，不能要求有限点
    # 近似值小于固定阈值；其理论零值由上方解析公式核查确认。
    if (cp$lambda_L_CS[i] > 0) {
      td_ok <- td_ok && abs(lam_l - cp$lambda_L_CS[i]) < 1e-4
    }
    if (cp$lambda_U_CS[i] > 0) {
      td_ok <- td_ok && abs(lam_u - cp$lambda_U_CS[i]) < 1e-4
    }
  }
  add("C30", "四族尾部相依公式及生存变换方向", "解析公式一致；非零尾部数值误差 < 1e-4；零尾近似值有限且非负",
      paste0("数值/理论（L 与 U）：", paste(num_tail, collapse = "; ")), td_ok)

  # ---------- 7.5 定价与分解层 ----------
  pr <- R$price
  p0_direct <- sum(PAYMENT * V_DISCOUNT^(0:(HORIZON - 1)) * (Sm$S_male * Sm$S_female)[1:HORIZON])
  pv_ind <- pr$annuity_pv[pr$copula == "independence"]
  add("C31", "独立情景现值可由 4.4 公式直算复核", "容差 1e-10",
      sprintf("表值 %.12f，直算 %.12f，差 %.3e", pv_ind, p0_direct, abs(pv_ind - p0_direct)),
      abs(pv_ind - p0_direct) < TOLERANCE)
  add("C32", "tau = 0 时 Copula 复现独立基准", "差值 < 1e-10", sprintf("%.3e", ind_eq), ind_eq < TOLERANCE)
  first <- vapply(seq_len(nrow(pr)), function(i) {
    d <- js[js$copula == pr$copula[i] & js$tau == pr$tau[i], ]
    PAYMENT * V_DISCOUNT^0 * d$p_joint[d$k == 0]
  }, 0)
  add("C33", "首期贡献 = PAYMENT × v^0 = 1", "全部情景等于 1",
      paste(format(first), collapse = ", "), all(first == PAYMENT))
  yd <- R$yearly; st <- R$stage
  dA <- function(fam, tt) pr$delta_A[pr$copula == fam & pr$tau == tt]
  e34 <- e35 <- e36 <- 0
  for (i in seq_len(nrow(pr))) {
    fam <- pr$copula[i]; tt <- pr$tau[i]
    y <- yd[yd$copula == fam & yd$tau == tt, ]
    s <- st[st$copula == fam & st$tau == tt, ]
    e34 <- max(e34, abs(sum(y$dk) - pr$delta_A[i]))
    e35 <- max(e35, abs(sum(s$sum_dk) - pr$delta_A[i]))
    e36 <- max(e36, abs(y$Dk[y$k == HORIZON - 1L] - pr$delta_A[i]))
  }
  add("C34", "恒等式一：sum_{k=0}^{49} d_k = ΔA", "容差 1e-10", sprintf("最大偏差 %.3e", e34), e34 < TOLERANCE)
  add("C35", "恒等式二：各阶段贡献之和 = ΔA", "容差 1e-10", sprintf("最大偏差 %.3e", e35), e35 < TOLERANCE)
  add("C36", "D_49 = ΔA", "容差 1e-10", sprintf("最大偏差 %.3e", e36), e36 < TOLERANCE)
  code06 <- paste(readLines("R/06_annuity.R", warn = FALSE), collapse = "\n")  # 直接读源文件，避免 deparse 自动换行
  bden <- grepl("(base-pv)/pv", gsub(" ", "", code06), fixed = TRUE)
  bchk <- max(abs(pr$B_pct - (pv_ind - pr$annuity_pv) / pr$annuity_pv * 100))
  add("C37", "B 的分母为 Copula 价格", "人工核对代码",
      sprintf("06_annuity.R 源码含 B_pct = (base - pv) / pv * 100：%s；按此定义复算最大差 %.3e", bden, bchk), bden && bchk < TOLERANCE)
  pos <- yd[yd$tau > 0, ]
  add("C38", "PQD 方向：tau > 0 时 delta_k >= 0", "全部满足",
      sprintf("最小 delta_k = %.3e", min(pos$delta_k)), all(pos$delta_k >= 0))
  pp <- pr[pr$tau > 0, ]
  add("C39", "PQD 方向：tau > 0 时 ΔA >= 0、B <= 0", "全部满足",
      sprintf("最小 ΔA = %.6f，最大 B = %.4f%%", min(pp$delta_A), max(pp$B_pct)),
      all(pp$delta_A >= 0) && all(pp$B_pct <= 0))
  monoD <- all(vapply(split(yd, list(yd$copula, yd$tau), drop = TRUE),
                      function(y) all(diff(y$Dk[order(y$k)]) >= -1e-15), logical(1)))
  add("C40", "D_k 单调不减", "对全部 k 成立", monoD, monoD)
  kk_cov <- unlist(lapply(seq_len(nrow(st)), function(i) st$k_from[i]:st$k_to[i]))
  n_scen <- nrow(pr)
  st_ok <- all(table(paste(st$copula, st$tau)) == 5) && length(kk_cov) == 50L * n_scen &&
    all(vapply(split(st, list(st$copula, st$tau), drop = TRUE), function(s)
      identical(sort(unlist(lapply(seq_len(nrow(s)), function(i) s$k_from[i]:s$k_to[i]))), 0:49), logical(1)))
  add("C41", "阶段分组覆盖", "5 个阶段、k 合计 50、无遗漏无重叠",
      sprintf("%d 个情景 × %d 阶段，k 覆盖 %d 个", n_scen, length(unique(st$stage)), length(kk_cov) / n_scen), st_ok)
  # C42：检查落盘结果表的小数位
  files <- list(
    tab_S_marginal.csv = character(0), tab_copula_params.csv = character(0),
    tab_joint_surv.csv = character(0), tab_price_main.csv = "B_pct",
    tab_decomp_yearly.csv = character(0), tab_stage_contrib.csv = c("share_pct", "base_share_pct"))
  c42_ok <- TRUE; c42_msg <- c()
  for (fn in names(files)) {
    ln <- readLines(file.path(DIR_TABLES, fn), warn = FALSE)
    hdr <- strsplit(ln[1], ",", fixed = TRUE)[[1]]
    cells <- do.call(rbind, strsplit(ln[-1], ",", fixed = TRUE))
    for (j in seq_along(hdr)) {
      x <- cells[, j]
      x <- x[x != "NA" & grepl("\\.", x)]
      if (!length(x)) next
      dec <- nchar(sub("^[^.]*\\.", "", x))
      want <- if (hdr[j] %in% files[[fn]]) PCT_DIGITS else ROUND_DIGITS
      if (hdr[j] %in% c("k", "tau", "year", "attained_age", "stage", "age_from", "age_to", "k_from", "k_to")) next
      if (!all(dec == want)) { c42_ok <- FALSE; c42_msg <- c(c42_msg, paste0(fn, ":", hdr[j])) }
    }
  }
  add("C42", "结果表数值精度", "概率/现值/参数 6 位小数，百分比 4 位小数",
      if (c42_ok) "全部符合" else paste("不符：", paste(c42_msg, collapse = ", ")), c42_ok)
  repro <- R$reproducibility
  if (is.null(repro)) {
    add("C43", "全流程可复现", "两次运行数值 CSV 与模型 RDS 逐字节一致；图件由 C46 和视觉渲染单独核查",
        "未执行自动复现检查", FALSE)
  } else {
    add("C43", "全流程可复现", "两次运行数值 CSV 与模型 RDS 逐字节一致；图件由 C46 和视觉渲染单独核查",
        paste0("自动复现：", repro$actual,
               "；明细见 output/logs/reproducibility_check.csv"),
        isTRUE(repro$pass))
  }
  # C44：扩展后必须有 1 个独立基准 + 4 族 × 4 个 tau = 17 个情景。
  expected_scenarios <- 1L + length(COPULA_MAIN) * length(TAU_GRID)
  scenario_ok <- nrow(pr) == expected_scenarios &&
    nrow(cp) == expected_scenarios &&
    all(table(cp$copula[cp$copula != "independence"]) == length(TAU_GRID)) &&
    all(COPULA_MAIN %in% cp$copula)
  add("C44", "扩展族与情景数量完整", "独立基准 + 四族各四个 tau，共 17 个情景",
      sprintf("价格表 %d 行，参数表 %d 行；族：%s",
              nrow(pr), nrow(cp), paste(unique(cp$copula), collapse = ", ")),
      scenario_ok)

  # C45：闭式参数反算与 Gaussian 的径向对称性。
  # 椭圆 Copula 满足 C^S(u,v)=C(u,v)，但主流程仍统一走生存变换。
  tau_err <- max(abs(cp$tau_check - cp$tau), na.rm = TRUE)
  radial_err <- 0
  probe <- c(0.05, 0.2, 0.5, 0.8, 0.95)
  for (i in which(cp$copula == "gaussian")) {
    th <- cp$theta[i]
    for (u0 in probe) for (v0 in probe) {
      radial_err <- max(radial_err, abs(
        survival_copula("gaussian", th, u0, v0) - copula_C("gaussian", th, u0, v0)))
    }
  }
  add("C45", "参数反算与 Gaussian 径向对称性", "tau 误差 < 1e-8；|C^S-C| < 1e-10",
      sprintf("最大 tau 误差 %.3e；Gaussian 最大径向对称差 %.3e", tau_err, radial_err),
      tau_err < FRANK_ROOT_TOL && radial_err < TOLERANCE)

  # C46：所有出版级图件均同时提供矢量 PDF 与高分辨率 PNG。
  expected_fig_stems <- c(
    "fig_lc_ax", "fig_lc_bx", "fig_lc_kt", "fig_mx_forecast",
    "fig_surv_marginal", "fig_joint_surv_indep", "fig_tau_price",
    "fig_deltaA_tau", "fig_joint_surv_family", "fig_delta_k",
    "fig_dk_year", "fig_Dk_cum", "fig_stage_contrib", "fig_tail_dependence",
    "fig_annual_decomp")
  expected_fig_files <- file.path(DIR_FIGURES, as.vector(outer(
    expected_fig_stems, c(".pdf", ".png"), paste0)))
  fig_exists <- file.exists(expected_fig_files)
  fig_size <- suppressWarnings(file.info(expected_fig_files)$size)
  actual_fig_files <- list.files(DIR_FIGURES, full.names = FALSE)
  figures_ok <- all(fig_exists) && all(is.finite(fig_size) & fig_size > 1000L) &&
    length(actual_fig_files) == length(expected_fig_files)
  add("C46", "出版级图件完整且无旧版残留", "15 个非空 PDF + 15 个非空 PNG，共 30 个文件",
      sprintf("PDF %d 个，PNG %d 个；缺失 %d 个；小于 1KB %d 个；目录总数 %d",
              sum(grepl("\\.pdf$", actual_fig_files)),
              sum(grepl("\\.png$", actual_fig_files)),
              sum(!fig_exists), sum(!is.finite(fig_size) | fig_size <= 1000L),
              length(actual_fig_files)), figures_ok)

  res <- do.call(rbind, out)
  res
}
