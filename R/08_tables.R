# ============================================================
# 08_tables.R —— 全部结果表输出（方案 6.4、6.5）
# 舍入只在最终结果表阶段进行；内部计算与核查使用全精度
# ============================================================

#' 按列类型舍入后写出 csv
#' pct_cols：百分比列，保留 PCT_DIGITS 位；其余数值列保留 ROUND_DIGITS 位
write_table <- function(df, path, pct_cols = character(0), digits_map = NULL) {
  out <- df
  for (nm in names(out)) {
    if (is.numeric(out[[nm]]) && !is.integer(out[[nm]])) {
      dg <- if (nm %in% pct_cols) PCT_DIGITS else ROUND_DIGITS
      if (!is.null(digits_map) && nm %in% names(digits_map)) dg <- digits_map[[nm]]
      out[[nm]] <- round(out[[nm]], dg)
      out[[nm]] <- sprintf(paste0("%.", dg, "f"), out[[nm]])
      out[[nm]][is.na(df[[nm]])] <- "NA"
    }
  }
  utils::write.table(out, path, sep = ",", row.names = FALSE, col.names = TRUE,
                     quote = FALSE, na = "NA", fileEncoding = "UTF-8", eol = "\n")
  invisible(path)
}

#' LC 参数长表
build_lc_params_table <- function(fits) {
  out <- list()
  for (sx in names(fits)) {
    f <- fits[[sx]]
    out[[length(out) + 1]] <- data.frame(sex = sx, param = "a_x", index = f$ages, value = as.numeric(f$a_x))
    out[[length(out) + 1]] <- data.frame(sex = sx, param = "b_x", index = f$ages, value = as.numeric(f$b_x))
    out[[length(out) + 1]] <- data.frame(sex = sx, param = "k_t", index = f$years, value = as.numeric(f$k_t))
  }
  do.call(rbind, out)
}

#' LC 诊断表
build_lc_diag_table <- function(fits) {
  do.call(rbind, lapply(names(fits), function(sx) {
    d <- fits[[sx]]$diagnostics
    names(d) <- sub("\\..*$", "", names(d))   # 去掉命名向量继承来的年份名
    r <- as.data.frame(as.list(unname(d)), check.names = FALSE)
    names(r) <- sub("\\..*$", "", names(d))
    cbind(data.frame(sex = sx, stringsAsFactors = FALSE), r)
  }))
}
