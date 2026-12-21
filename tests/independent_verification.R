# ============================================================
# independent_verification.R —— 第三阶段独立复核
# 不调用 R/ 下的主流程函数，直接用另一条代码路径重算关键结果，
# 并与 output/tables 中第二阶段交付的结果表比对。
# 运行：在项目根目录 Rscript tests/independent_verification.R
# ============================================================

# 允许从任意工作目录调用：将工作目录切换到 tests/ 的上一级项目根目录。
args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args, value = TRUE)
if (length(file_arg) == 1L) {
  test_dir <- dirname(normalizePath(sub("^--file=", "", file_arg)))
  setwd(dirname(test_dir))
}

suppressPackageStartupMessages(library(copula))

out <- character(0)
say <- function(...) {
  line <- paste0(...)
  out <<- c(out, line)
  cat(line, "\n")
}

stopifnot(file.exists("data/processed/mx_aus_1x1.csv"))
df <- read.csv("data/processed/mx_aus_1x1.csv", stringsAsFactors = FALSE)
stopifnot(nrow(df) == 10201L)

ages <- 0:100; years <- 1921:2021
build_mat <- function(col) {
  m <- matrix(NA_real_, 101, 101, dimnames = list(ages, years))
  m[cbind(match(df$age, ages), match(df$year, years))] <- df[[col]]
  m
}

# ---- 1. 独立重做 LC 拟合 ----
fit_one <- function(mx) {
  y <- log(mx); a <- rowMeans(y); M <- sweep(y, 1, a, "-")
  sv <- svd(M)
  b <- sv$u[, 1]; k <- sv$d[1] * sv$v[, 1]
  sb <- sum(b); kbar <- mean(k)
  b2 <- b / sb
  k2 <- (k - kbar) * sb
  a2 <- a + b2 * kbar * sb
  list(a = a2, b = b2, k = k2, ve = sv$d[1]^2 / sum(sv$d^2),
       rmse = sqrt(mean((M - outer(b2, k2))^2)))
}
lf <- fit_one(build_mat("mx_female"))
lm <- fit_one(build_mat("mx_male"))
pars <- read.csv("output/tables/tab_lc_params.csv")
diag <- read.csv("output/tables/tab_lc_diag.csv")
get_par <- function(sx, p) {
  d <- pars[pars$sex == sx & pars$param == p, ]
  d <- d[order(d$index), ]
  d$value
}
check_ab <- max(
  abs(lf$a - get_par("female", "a_x")), abs(lf$b - get_par("female", "b_x")),
  abs(lm$a - get_par("male", "a_x")),   abs(lm$b - get_par("male", "b_x"))
)
check_k <- max(abs(lf$k - get_par("female", "k_t")),
               abs(lm$k - get_par("male", "k_t")))
check_diag <- max(
  abs(lf$ve - diag$var_explained[diag$sex == "female"]),
  abs(lm$ve - diag$var_explained[diag$sex == "male"]),
  abs(lf$rmse - diag$rmse[diag$sex == "female"]),
  abs(lm$rmse - diag$rmse[diag$sex == "male"])
)
say(sprintf("[1] LC refit vs delivered tables: max abs diff a/b=%.3g, k_t=%.3g, diag=%.3g",
            check_ab, check_k, check_diag))
stopifnot(check_ab < 1e-6, check_k < 1e-6, check_diag < 1e-6)

# ---- 2. 用交付的预测表独立重算队列生存概率 ----
sm <- read.csv("output/tables/tab_S_marginal.csv")
fc <- read.csv("output/tables/tab_mx_forecast.csv")
get_q <- function(sex, age, year) {
  r <- fc[fc$sex == sex & fc$age == age & fc$year == year, ]
  stopifnot(nrow(r) == 1L)
  r$qx_hat
}
S_indep <- function(sex) {
  s <- 1; res <- 1
  for (k in 1:50) {
    q <- get_q(sex, 45 + k - 1, 2021 + k - 1)
    s <- s * (1 - q)
    res <- c(res, s)
  }
  res
}
Sf2 <- S_indep("female"); Sm2 <- S_indep("male")
check_S <- max(abs(Sf2 - sm$S_female), abs(Sm2 - sm$S_male))
say(sprintf("[2] Independent cohort survival recomputation vs tab_S_marginal: max abs diff=%.3g",
            check_S))
stopifnot(check_S < 1e-5)  # 交付表按 6 位小数落盘，50 步累乘有舍入差

# ---- 3. 用 copula 包独立重算全部 Copula 情景价格 ----
pr <- read.csv("output/tables/tab_price_main.csv")
u <- sm$S_male; v <- sm$S_female
v_disc <- 1 / 1.03
price_check <- numeric(0)
for (i in seq_len(nrow(pr))) {
  if (pr$copula[i] == "independence") next
  fam <- pr$copula[i]; tt <- pr$tau[i]
  cop <- switch(fam,
    clayton = claytonCopula(param = iTau(claytonCopula(), tt)),
    frank = frankCopula(param = iTau(frankCopula(), tt)),
    gumbel = gumbelCopula(param = iTau(gumbelCopula(), tt), dim = 2),
    gaussian = normalCopula(param = iTau(normalCopula(), tt), dim = 2, dispstr = "un"),
    stop("Unknown copula family in independent check: ", fam))
  p <- u + v - 1 + pCopula(cbind(1 - u, 1 - v), cop)
  pv <- sum(v_disc^(0:49) * p[1:50])
  price_check <- c(price_check, abs(pv - pr$annuity_pv[i]))
  stopifnot(abs(tau(cop) - tt) < 1e-8)
}
ind_pv <- sum(v_disc^(0:49) * (u * v)[1:50])
ind_err <- abs(ind_pv - pr$annuity_pv[pr$copula == "independence"])
say(sprintf("[3] Price recomputation from delivered S_marginal (copula pkg): max Copula diff=%.3g, independence diff=%.3g",
            max(price_check), ind_err))
stopifnot(max(price_check) < 1e-5, ind_err < 1e-5)

# ---- 4. 用交付 CSV 核对两条恒等式 ----
dc <- read.csv("output/tables/tab_decomp_yearly.csv")
st <- read.csv("output/tables/tab_stage_contrib.csv")
id_err <- 0; st_err <- 0
for (i in seq_len(nrow(pr))) {
  fam <- pr$copula[i]; tt <- pr$tau[i]
  a <- dc[dc$copula == fam & abs(dc$tau - tt) < 1e-12, ]
  b <- st[st$copula == fam & abs(st$tau - tt) < 1e-12, ]
  id_err <- max(id_err, abs(sum(a$dk) - pr$delta_A[i]))
  st_err <- max(st_err, abs(sum(b$sum_dk) - pr$delta_A[i]))
}
say(sprintf("[4] Identity checks from delivered CSVs (rounded 6dp): sum(dk) err=%.3g, stage err=%.3g",
            id_err, st_err))
stopifnot(id_err < 1e-5, st_err < 1e-5)

say("Independent verification finished.")
writeLines(out, "output/logs/independent_verification.txt", useBytes = TRUE)
