# ============================================================
# 04_survival.R —— 45 岁队列边际生存概率（方案 4.3）
# ============================================================

#' 45 岁队列边际生存概率（对角线取值）
#'
#' S(k) = prod_{j=0}^{k-1} (1 - q_{45+j, t0+j})，(x, t) = (45+j, 2021+j)
#' 返回 k=0..horizon（含 S(0)=1, S(50)）；
#' year = 2021+k 是第 k 个保单年度初的日历年份（k=50 对应 2071 年初，
#' 计算 S(50) 只用到 2021—2070 年死亡率；2022—2071 均已在预测表中，
#' 其中 2071 年不参与 50 年期年金/生存概率计算）。
cohort_survival <- function(qx_mat, issue_age = ISSUE_AGE,
                            base_year  = BASE_YEAR,
                            horizon    = HORIZON) {
  k <- 0:horizon
  S <- numeric(length(k))
  S[1] <- 1
  for (kk in 1:horizon) {
    j <- 0:(kk - 1)
    x <- issue_age + j
    t <- base_year + j
    q <- qx_mat[cbind(match(as.character(x), rownames(qx_mat)),
                      match(as.character(t), colnames(qx_mat)))]
    stopifnot(!any(is.na(q)))
    S[kk + 1] <- prod(1 - q)
  }
  data.frame(k = k, attained_age = issue_age + k, year = base_year + k, S = S)
}

#' 生成 tab_S_marginal（男女合并宽表）
build_marginal_table <- function(S_female, S_male) {
  stopifnot(identical(S_female$k, S_male$k))
  data.frame(k = S_female$k, attained_age = S_female$attained_age,
             year = S_female$year, S_female = S_female$S, S_male = S_male$S)
}

#' 下游读取边际表的唯一入口（从落盘文件读取）
#' 说明：落盘表按 6 位小数保存，S4—S6 下游一律读取该表（唯一来源原则），
#' 因此价格表末位与“用全精度 S 重算”可能有 1e-6 量级舍入差，属预期口径。
read_marginal_table <- function(path = file.path(DIR_TABLES, "tab_S_marginal.csv")) {
  utils::read.csv(path, stringsAsFactors = FALSE)
}
