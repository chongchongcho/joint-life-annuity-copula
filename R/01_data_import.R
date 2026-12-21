# ============================================================
# 01_data_import.R —— 读取 HMD Mx_1x1、清洗（R1—R8）、质量检查（A1—A12）
# ============================================================

# 保存原始读取信息，供质量检查使用（剔除 110+ 后的行数等）
.raw_info <- new.env(parent = emptyenv())

#' 读取并清洗 HMD Mx_1x1 文件
#'
#' @param path 原始文件路径
#' @return data.frame(year, age, mx_female, mx_male)，已剔除 110+ 与 Total
read_hmd_mx <- function(path = RAW_FILE) {
  lines <- readLines(path, warn = FALSE, encoding = "UTF-8")
  # R1：定位以 Year 开头的表头行
  hdr <- grep("^\\s*Year\\b", lines)
  stopifnot(length(hdr) == 1L)
  body <- lines[(hdr + 1L):length(lines)]
  body <- body[nzchar(trimws(body))]
  raw <- utils::read.table(text = body, header = FALSE, sep = "",
                           strip.white = TRUE, colClasses = "character",
                           quote = "", comment.char = "")
  stopifnot(ncol(raw) == 5L)
  names(raw) <- c("Year", "Age", "Female", "Male", "Total")
  # R1 断言：首行数据为 1921 / 0
  stopifnot(raw$Year[1] == "1921", raw$Age[1] == "0")
  .raw_info$n_data_rows <- nrow(raw)
  .raw_info$first_row <- raw[1, ]

  # R3：缺失标记 "." 转 NA（先确认 "." 是唯一的非数值标记）
  for (col in c("Female", "Male", "Total")) {
    bad <- !(raw[[col]] == "." | grepl("^[+-]?[0-9]*\\.?[0-9]+([eE][+-]?[0-9]+)?$", raw[[col]]))
    if (any(bad)) stop("发现非数值且非 '.' 的标记：", paste(unique(raw[[col]][bad]), collapse = ", "))
  }
  num <- function(x) suppressWarnings(as.numeric(ifelse(x == ".", NA_character_, x)))
  raw$Female <- num(raw$Female)
  raw$Male   <- num(raw$Male)
  raw$Total  <- num(raw$Total)
  raw$Year   <- as.integer(raw$Year)

  # 附录 C 比对：缺失与零值（含 110+ 与剔除 110+ 两种口径）
  noopen <- raw$Age != "110+"
  .raw_info$appendix <- list(
    female_missing = sum(is.na(raw$Female[noopen])),
    male_missing   = sum(is.na(raw$Male[noopen])),
    female_zero    = sum(raw$Female[noopen] == 0, na.rm = TRUE),
    male_zero      = sum(raw$Male[noopen] == 0, na.rm = TRUE),
    female_missing_ages = sort(unique(raw$Age[noopen & is.na(raw$Female)])),
    male_missing_ages   = sort(unique(raw$Age[noopen & is.na(raw$Male)])),
    dup = sum(duplicated(raw[, c("Year", "Age")]))
  )

  # R4：剔除开口组 "110+"
  df <- raw[noopen, ]
  .raw_info$n_after_drop_open <- nrow(df)
  .raw_info$rows_per_year_after_drop <- as.integer(table(df$Year))
  stopifnot(.raw_info$n_after_drop_open == 11110L)          # R8
  stopifnot(all(.raw_info$rows_per_year_after_drop == 110L))

  # R2：Age 转整数（此时已无 "110+"）
  df$Age <- as.integer(df$Age)
  # R5：剔除 Total 列
  df <- df[, c("Year", "Age", "Female", "Male")]
  # R7：排序
  df <- df[order(df$Year, df$Age), ]
  rownames(df) <- NULL
  out <- data.frame(year = df$Year, age = df$Age,
                    mx_female = df$Female, mx_male = df$Male)
  out
}

#' 截取拟合年龄范围
filter_fit_range <- function(df, age_min = FIT_AGE_MIN,
                             age_max = FIT_AGE_MAX) {
  out <- df[df$age >= age_min & df$age <= age_max, ]
  out <- out[order(out$year, out$age), ]
  rownames(out) <- NULL
  out
}

#' 将清洗后长表转换为LC输入矩阵（行=年龄，列=年份）
mx_to_matrix <- function(df, sex) {
  stopifnot(sex %in% FIT_SEXES)
  col <- paste0("mx_", sex)
  ages  <- sort(unique(df$age))
  years <- sort(unique(df$year))
  m <- matrix(NA_real_, nrow = length(ages), ncol = length(years),
              dimnames = list(as.character(ages), as.character(years)))
  m[cbind(match(df$age, ages), match(df$year, years))] <- df[[col]]
  attr(m, "ages") <- ages
  attr(m, "years") <- years
  m
}

#' 构造一条核查记录（统一字段：check_id, check_desc, expected, actual, pass）
.mk_check <- function(id, desc, expected, actual, pass) {
  data.frame(check_id = id, check_desc = desc,
             expected = as.character(expected), actual = as.character(actual),
             pass = isTRUE(pass), stringsAsFactors = FALSE)
}

#' 数据质量检查 A1—A12
check_data_quality <- function(df) {
  rows <- list()
  n_open <- .raw_info$n_after_drop_open
  rows[[length(rows) + 1]] <- .mk_check("A1", "拟合落盘数据行数（0—100岁）；剔除110+后原始行数",
    "10201；剔除110+后11110", paste0(nrow(df), "；", n_open),
    nrow(df) == 10201L && n_open == 11110L)
  yrs <- sort(unique(df$year))
  rows[[length(rows) + 1]] <- .mk_check("A2", "年份集合", "1921:2021 连续，101 个",
    paste0(min(yrs), ":", max(yrs), "，", length(yrs), " 个"),
    identical(as.integer(yrs), as.integer(SAMPLE_YEARS)))
  rpy <- as.integer(table(df$year))
  rows[[length(rows) + 1]] <- .mk_check("A3", "拟合落盘数据每年年龄行数", "恒为101",
    paste0("min=", min(rpy), ", max=", max(rpy)), all(rpy == 101L))
  ndup <- sum(duplicated(df[, c("year", "age")]))
  rows[[length(rows) + 1]] <- .mk_check("A4", "Year × Age 重复数", "0", ndup, ndup == 0L)
  rows[[length(rows) + 1]] <- .mk_check("A5", "年龄范围", "最小 0，最大 100",
    paste0("最小 ", min(df$age), "，最大 ", max(df$age)),
    min(df$age) == 0L && max(df$age) == 100L)
  nna <- sum(is.na(df$mx_female)) + sum(is.na(df$mx_male))
  rows[[length(rows) + 1]] <- .mk_check("A6", "0—100 岁内 Female/Male 缺失数", "0", nna, nna == 0L)
  nz <- sum(df$mx_female == 0, na.rm = TRUE) + sum(df$mx_male == 0, na.rm = TRUE)
  rows[[length(rows) + 1]] <- .mk_check("A7", "0—100 岁内 Female/Male 零值数", "0", nz, nz == 0L)
  nneg <- sum(df$mx_female < 0, na.rm = TRUE) + sum(df$mx_male < 0, na.rm = TRUE)
  rows[[length(rows) + 1]] <- .mk_check("A8", "0—100 岁内负值数", "0", nneg, nneg == 0L)
  sub <- df[df$age >= ISSUE_AGE & df$age <= PRICING_AGE_MAX, ]
  bad_sub <- sum(is.na(sub$mx_female)) + sum(is.na(sub$mx_male)) +
    sum(sub$mx_female == 0, na.rm = TRUE) + sum(sub$mx_male == 0, na.rm = TRUE)
  rows[[length(rows) + 1]] <- .mk_check("A9", "45—94 岁单元数（每性别）", "5050，且缺失/零值均为 0",
    paste0(nrow(sub), "，缺失/零值 ", bad_sub), nrow(sub) == 5050L && bad_sub == 0L)
  rf <- range(sub$mx_female); rm_ <- range(sub$mx_male)
  rows[[length(rows) + 1]] <- .mk_check("A10", "45—94岁 m 取值范围",
    "均大于0；参考实测：女 [0.000997, 0.446905]，男 [0.001747, 0.471831]",
    sprintf("女 [%.6f, %.6f]，男 [%.6f, %.6f]", rf[1], rf[2], rm_[1], rm_[2]),
    rf[1] > 0 && rm_[1] > 0 &&
      isTRUE(all.equal(rf, c(0.000997, 0.446905), tolerance = 1e-9)) &&
      isTRUE(all.equal(rm_, c(0.001747, 0.471831), tolerance = 1e-9)))
  cols_ok <- identical(names(df), c("year", "age", "mx_female", "mx_male"))
  fn_args <- unique(unlist(lapply(list(mx_to_matrix, fit_lc), function(f) names(formals(f)))))
  no_total_arg <- !any(grepl("total", fn_args, ignore.case = TRUE))
  rows[[length(rows) + 1]] <- .mk_check("A11", "Total 列未被引用", "建模函数入参不含 Total，落盘数据无 Total 列",
    paste0("落盘列：", paste(names(df), collapse = "/"), "；建模函数参数：", paste(fn_args, collapse = "/")),
    cols_ok && no_total_arg)
  tmp <- tempfile(fileext = ".csv")
  utils::write.csv(df, tmp, row.names = FALSE)
  back <- utils::read.csv(tmp)
  unlink(tmp)
  rows[[length(rows) + 1]] <- .mk_check("A12", "落盘文件可被重新读入且行数一致", "10201",
    nrow(back), nrow(back) == 10201L && nrow(back) == nrow(df))
  do.call(rbind, rows)
}

#' 落盘（保留原始 6 位小数，不舍入）
write_processed <- function(df, path = file.path(DIR_PROCESSED, "mx_aus_1x1.csv")) {
  utils::write.table(df, path, sep = ",", row.names = FALSE, col.names = TRUE, quote = FALSE,
                     fileEncoding = "UTF-8", eol = "\n")  # 不含引号（方案 2.5）
  invisible(path)
}
