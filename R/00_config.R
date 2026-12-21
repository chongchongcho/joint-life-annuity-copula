# ============================================================
# 00_config.R —— 全局参数，业务脚本不得硬编码数值
# ============================================================

# ---- 数据 ----
RAW_FILE        <- "data/raw/Mx_1x1 Australia.txt"
PROCESSED_FILE  <- "data/processed/mx_aus_1x1.csv"
COUNTRY         <- "Australia"
SAMPLE_YEARS    <- 1921:2021
BASE_YEAR       <- 2021L
FIT_AGE_MIN     <- 0L
FIT_AGE_MAX     <- 100L
FIT_SEXES       <- c("female", "male")

# ---- 产品 ----
ISSUE_AGE       <- 45L
HORIZON         <- 50L
PAYMENT         <- 1
DISCOUNT_RATE   <- 0.03          # 已确认：固定采用3%
V_DISCOUNT      <- 1 / (1 + DISCOUNT_RATE)
# 按任务书/AI 指南“预测未来 50 年”：2022—2071 共 50 个预测年。
# 注：50 年期年金（k=0..49）与 S(50) 只用到 2021 观测 + 2022—2070 预测；
# 2071 年预测用于完整履行“预测 50 年”的交付口径，不进入定价。
FORECAST_YEARS  <- 2022:2071
PRICING_AGE_MAX <- ISSUE_AGE + HORIZON - 1L   # 94：对角线取值所需最大年龄

# ---- 相依情景 ----
TAU_GRID        <- c(0.2, 0.4, 0.6, 0.8)
TAU_STRESS      <- 0.8
# 四个非独立族覆盖三类相依形态：Clayton（生存上尾）、
# Gumbel（生存下尾）、Frank 与 Gaussian（无尾部相依）。
COPULA_MAIN     <- c("clayton", "frank", "gumbel", "gaussian")
COPULA_ALL      <- COPULA_MAIN

# ---- 阶段分组（到达年龄，左闭右开）----
STAGE_BREAKS    <- c(45, 55, 65, 75, 85, 95)

# ---- 数值与输出 ----
ROUND_DIGITS    <- 6L
PCT_DIGITS      <- 4L
SEED            <- 20261214L       # 固定随机种子（本项目无随机模拟，仅为可复现保险）
TOLERANCE       <- 1e-10
FRANK_ROOT_INTERVAL <- c(1e-4, 50)   # 方案 4.5.2
FRANK_ROOT_TOL      <- 1e-8
CLAYTON_THETA_EXPECT <- c(0.5, 4/3, 3, 8)  # 方案 4.5.3，用于 C22
# 是否在主流程中自动启动第二个 R 进程做逐字节复现（C43）。
# 日常快速调试可设 FALSE；正式交付必须设 TRUE。
RUN_REPRODUCTION <- TRUE

# ---- LC 诊断年龄段（方案 4.1.3）----
DIAG_AGE_BANDS  <- list(c(45, 54), c(55, 64), c(65, 74), c(75, 84), c(85, 94))

# ---- 路径 ----
DIR_RAW         <- "data/raw"
DIR_PROCESSED   <- "data/processed"
DIR_OUTPUT      <- "output"
DIR_TABLES      <- "output/tables"
DIR_FIGURES     <- "output/figures"
DIR_LOGS        <- "output/logs"

# ---- 依赖 ----
REQUIRED_PKGS <- c("copula", "ggplot2", "dplyr", "tidyr",
                   "readr", "patchwork", "scales", "mvtnorm", "ragg")
