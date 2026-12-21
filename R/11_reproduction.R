# ============================================================
# 11_reproduction.R —— C43 自动化复现检查
# 在临时目录复制代码 + 原始数据，启动全新 R 子进程重跑 main.R，
# 比较处理后数据、数值结果表和模型 RDS 是否逐字节一致。
# output/logs 含运行时间，PDF/PNG 含图形设备元数据，均不参与 MD5；
# 图件改由 C46 的完整性检查与交付前视觉渲染复核。
# ============================================================

#' 收集需要参与逐字节比对的输出文件相对路径
#' （data/processed、output/tables、output/*.rds；图件不参与字节级 MD5）
.collect_core_outputs <- function(root) {
  dirs <- c(DIR_PROCESSED, DIR_TABLES, DIR_FIGURES)
  rel <- character(0)
  for (d in dirs) {
    dd <- file.path(root, d)
    if (dir.exists(dd)) {
      fs <- list.files(dd, recursive = TRUE, full.names = FALSE)
      # cairo_pdf 与 PNG 图形设备可能写入时间戳、字体渲染或设备元数据，
      # 图形文件不参与字节级 MD5 比对；C46 核查图件完整性与非空，
      # 交付前另将所有 PDF/PNG 渲染为页面进行视觉复核。
      # 数值 CSV 与模型 RDS 必须逐字节一致。
      if (identical(d, DIR_FIGURES)) next
      rel <- c(rel, file.path(d, fs))
    }
  }
  rds <- list.files(file.path(root, DIR_OUTPUT), pattern = "\\.rds$",
                    full.names = FALSE)
  rel <- c(rel, file.path(DIR_OUTPUT, rds))
  sort(unique(rel))
}

#' 在临时干净副本中启动新 R 子进程重跑 main.R，逐字节比较核心输出
#' @return list(pass, actual, files_compared, mismatches)
.verify_reproduction <- function(project_root = getwd()) {
  # 子进程内不再递归执行复现检查
  if (identical(Sys.getenv("A1_REPRO_CHILD"), "1")) {
    return(list(pass = TRUE,
                actual = "复现子进程（C43 由父进程比对）",
                files_compared = 0L, mismatches = 0L))
  }
  tmp <- tempfile("a1_repro_")
  dir.create(tmp, recursive = TRUE)
  dir.create(file.path(tmp, "data"), recursive = TRUE)
  ok_copy <- isTRUE(file.copy(file.path(project_root, "R"), tmp, recursive = TRUE)) &&
    isTRUE(file.copy(file.path(project_root, "main.R"), tmp)) &&
    isTRUE(file.copy(file.path(project_root, "data", "raw"),
                     file.path(tmp, "data"), recursive = TRUE))
  if (!ok_copy) {
    return(list(pass = FALSE, actual = "无法复制代码或原始数据到临时目录",
                files_compared = 0L, mismatches = 0L))
  }

  rscript <- Sys.which("Rscript")
  if (!nzchar(rscript)) rscript <- file.path(R.home("bin"), "Rscript.exe")
  owd <- getwd()
  old_child_env <- Sys.getenv("A1_REPRO_CHILD", unset = NA_character_)
  on.exit({
    setwd(owd)
    if (is.na(old_child_env)) Sys.unsetenv("A1_REPRO_CHILD") else
      Sys.setenv(A1_REPRO_CHILD = old_child_env)
  }, add = TRUE)

  setwd(tmp)
  out_log <- file.path(tmp, "child_stdout.log")
  err_log <- file.path(tmp, "child_stderr.log")
  Sys.setenv(A1_REPRO_CHILD = "1")
  status <- suppressWarnings(system2(rscript, args = "main.R",
                                     stdout = out_log, stderr = err_log))
  setwd(owd)
  if (!identical(as.integer(status), 0L)) {
    err_tail <- if (file.exists(err_log))
      paste(utils::tail(readLines(err_log, warn = FALSE), 6), collapse = " | ") else ""
    return(list(pass = FALSE,
                actual = sprintf("复现子进程失败（exit=%s）：%s", status, err_tail),
                files_compared = 0L, mismatches = 0L))
  }

  rel_parent <- .collect_core_outputs(project_root)
  rel_child  <- .collect_core_outputs(tmp)
  all_rel <- sort(union(rel_parent, rel_child))
  details <- vector("list", length(all_rel))
  mismatches <- 0L
  for (i in seq_along(all_rel)) {
    rel <- all_rel[i]
    fp <- file.path(project_root, rel)
    fc <- file.path(tmp, rel)
    ep <- file.exists(fp); ec <- file.exists(fc)
    if (ep && ec) {
      mp <- unname(tools::md5sum(fp))
      mc <- unname(tools::md5sum(fc))
      same <- identical(mp, mc)
      if (!same) mismatches <- mismatches + 1L
      details[[i]] <- data.frame(
        relative_file = rel,
        status = if (same) "identical" else "different",
        md5_parent = mp, md5_child = mc, stringsAsFactors = FALSE
      )
    } else if (ep) {
      mismatches <- mismatches + 1L
      details[[i]] <- data.frame(
        relative_file = rel, status = "only_parent",
        md5_parent = unname(tools::md5sum(fp)), md5_child = NA_character_,
        stringsAsFactors = FALSE
      )
    } else {
      mismatches <- mismatches + 1L
      details[[i]] <- data.frame(
        relative_file = rel, status = "only_child",
        md5_parent = NA_character_, md5_child = unname(tools::md5sum(fc)),
        stringsAsFactors = FALSE
      )
    }
  }
  det <- do.call(rbind, details)
  dir.create(DIR_LOGS, recursive = TRUE, showWarnings = FALSE)
  utils::write.csv(det, file.path(DIR_LOGS, "reproducibility_check.csv"),
                   row.names = FALSE)
  nf <- length(all_rel)
  list(
    pass = nf > 0L && mismatches == 0L,
    actual = sprintf("%d 个数值 CSV/RDS 核心文件逐字节比对，差异 %d 个（logs 与图形设备元数据除外）",
                     nf, mismatches),
    files_compared = nf, mismatches = mismatches
  )
}

#' 供 main.R 调用：子进程直接跳过，父进程执行真实复现比对
verify_reproduction <- function(project_root = getwd()) {
  .verify_reproduction(project_root)
}
