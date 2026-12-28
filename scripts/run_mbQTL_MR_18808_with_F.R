# ==============================================================================
# Script name: run_mbQTL_MR_18808_with_F.R
# Runtime: Linux server
#
# Purpose:
#   1. Run the mbQTL two-sample MR analysis against GCST90018808.
#   2. Explicitly calculate and save per-SNP F statistics and R2.
#   3. Optionally remove weak instruments with F < 10.
#
# F_statistic = (beta.exposure / se.exposure)^2
# R2_exposure = F_statistic / (F_statistic + N.exposure - 2)
# ==============================================================================

suppressPackageStartupMessages({
  library(TwoSampleMR)
  library(ieugwasr)
  library(tidyverse)
  library(data.table)
  library(VariantAnnotation)
  library(gwasglue)
})

# ----------------- 0. Analysis parameters -----------------

vcf_path <- "/data8/zengb/ebi-a-GCST90018808.vcf.gz"
mbqtl_dir <- "/data8/zengb/211_MR"

# 新输出目录，不覆盖原始结果
output_base_dir <- "/data8/zengb/211_MR/MR_Results_GCST90018808_with_F"

plink_path <- "/data8/zengb/plink"
bfile_path <- "/data8/zengb/EUR"

# 工具变量筛选与 LD clumping 参数
p_threshold <- 1e-5
clump_kb <- 10000
clump_r2 <- 0.001
clump_p <- 1e-5

# 弱工具变量阈值
f_threshold <- 10

# TRUE：删除 F < 10 的弱工具变量
# FALSE：不删除，只计算并输出 F 值
apply_f_filter <- TRUE

if (!file.exists(vcf_path)) {
  stop(
    paste0(
      "错误：找不到结局 VCF 文件，请确认路径是否正确：",
      vcf_path
    )
  )
}

if (!dir.exists(mbqtl_dir)) {
  stop(paste0("错误：找不到 mbQTL 目录：", mbqtl_dir))
}

if (!file.exists(plink_path)) {
  stop(paste0("错误：找不到 PLINK 可执行文件：", plink_path))
}

if (!file.exists(paste0(bfile_path, ".bed"))) {
  stop(
    paste0(
      "错误：找不到 PLINK 二进制参考面板 bed 文件：",
      bfile_path,
      ".bed"
    )
  )
}

if (!dir.exists(output_base_dir)) {
  dir.create(output_base_dir, recursive = TRUE)
}

# ----------------- Helper functions -----------------

first_match <- function(x) {
  if (length(x) == 0L) {
    return(NA_character_)
  }
  x[[1L]]
}

safe_numeric <- function(x) {
  as.numeric(as.character(x))
}

# 计算每个 SNP 的 F 值、R2 和弱工具变量标记
#
# 单 SNP F 值：
#   F = (beta / SE)^2
#
# 单 SNP R2 近似值：
#   R2 = F / (F + N - 2)
#
# F 值只需要 beta 和 SE；
# R2 还需要有效样本量 N。
add_strength_metrics <- function(dat, f_cutoff = 10) {
  if (!"beta.exposure" %in% names(dat)) {
    stop("add_strength_metrics() 需要 beta.exposure 字段。")
  }

  if (!"se.exposure" %in% names(dat)) {
    stop("add_strength_metrics() 需要 se.exposure 字段。")
  }

  if (!"samplesize.exposure" %in% names(dat)) {
    dat$samplesize.exposure <- NA_real_
  }

  dat$beta.exposure <- safe_numeric(dat$beta.exposure)
  dat$se.exposure <- safe_numeric(dat$se.exposure)
  dat$samplesize.exposure <- safe_numeric(dat$samplesize.exposure)

  dat$F_statistic <- NA_real_

  valid_beta_se <- is.finite(dat$beta.exposure) &
    is.finite(dat$se.exposure) &
    dat$se.exposure > 0

  dat$F_statistic[valid_beta_se] <-
    (dat$beta.exposure[valid_beta_se] /
       dat$se.exposure[valid_beta_se])^2

  dat$R2_exposure <- NA_real_

  valid_r2 <- valid_beta_se &
    is.finite(dat$samplesize.exposure) &
    dat$samplesize.exposure > 2 &
    is.finite(dat$F_statistic)

  dat$R2_exposure[valid_r2] <-
    dat$F_statistic[valid_r2] /
    (
      dat$F_statistic[valid_r2] +
        dat$samplesize.exposure[valid_r2] - 2
    )

  dat$weak_instrument <- NA

  valid_f <- is.finite(dat$F_statistic)

  dat$weak_instrument[valid_f] <-
    dat$F_statistic[valid_f] < f_cutoff

  dat
}

strength_columns <- function(dat) {
  wanted <- c(
    "SNP",
    "exposure",
    "id.exposure",
    "beta.exposure",
    "se.exposure",
    "pval.exposure",
    "samplesize.exposure",
    "F_statistic",
    "R2_exposure",
    "weak_instrument",
    "effect_allele.exposure",
    "other_allele.exposure"
  )

  intersect(wanted, names(dat))
}

write_strength_table <- function(dat, path) {
  cols <- strength_columns(dat)
  fwrite(as.data.table(dat[, cols, drop = FALSE]), path)
}

summarise_strength <- function(dat, stage, f_cutoff = 10) {
  if (nrow(dat) == 0L || !"F_statistic" %in% names(dat)) {
    return(
      data.frame(
        stage = stage,
        n_snp = 0L,
        n_with_f = 0L,
        n_f_ge_10 = 0L,
        min_F = NA_real_,
        mean_F = NA_real_,
        median_F = NA_real_,
        max_F = NA_real_,
        total_R2 = NA_real_,
        stringsAsFactors = FALSE
      )
    )
  }

  f <- safe_numeric(dat$F_statistic)
  valid_f <- is.finite(f)

  r2 <- if ("R2_exposure" %in% names(dat)) {
    safe_numeric(dat$R2_exposure)
  } else {
    rep(NA_real_, nrow(dat))
  }

  data.frame(
    stage = stage,
    n_snp = nrow(dat),
    n_with_f = sum(valid_f),
    n_f_ge_10 = sum(valid_f & f >= f_cutoff),
    min_F = if (any(valid_f)) min(f[valid_f]) else NA_real_,
    mean_F = if (any(valid_f)) mean(f[valid_f]) else NA_real_,
    median_F = if (any(valid_f)) median(f[valid_f]) else NA_real_,
    max_F = if (any(valid_f)) max(f[valid_f]) else NA_real_,
    total_R2 = if (any(is.finite(r2))) {
      sum(r2[is.finite(r2)])
    } else {
      NA_real_
    },
    stringsAsFactors = FALSE
  )
}

make_status_summary <- function(
    exposure_name,
    status,
    stage = "status") {
  data.frame(
    exposure = exposure_name,
    stage = stage,
    status = status,
    n_snp = NA_integer_,
    n_with_f = NA_integer_,
    n_f_ge_10 = NA_integer_,
    min_F = NA_real_,
    mean_F = NA_real_,
    median_F = NA_real_,
    max_F = NA_real_,
    total_R2 = NA_real_,
    stringsAsFactors = FALSE
  )
}

make_strength_summary <- function(
    exposure_name,
    dat,
    stage,
    status = "completed") {
  out <- summarise_strength(
    dat,
    stage,
    f_cutoff = f_threshold
  )

  out$exposure <- exposure_name
  out$status <- status

  out[, c(
    "exposure",
    "stage",
    "status",
    "n_snp",
    "n_with_f",
    "n_f_ge_10",
    "min_F",
    "mean_F",
    "median_F",
    "max_F",
    "total_R2"
  )]
}

# ----------------- 1. Read validation outcome VCF -----------------

cat(
  paste0(
    "[",
    Sys.time(),
    "] 开始读取验证队列 VCF 结局数据...\n"
  )
)

outcome_vcf <- readVcf(vcf_path)
outcome_raw <- gwasvcf_to_TwoSampleMR(outcome_vcf)

snp_col <- first_match(
  grep("SNP", names(outcome_raw), value = TRUE)
)

beta_col <- first_match(
  grep("beta", names(outcome_raw), value = TRUE)
)

se_col <- first_match(
  grep("se", names(outcome_raw), value = TRUE)
)

ea_col <- first_match(
  grep("effect_allele", names(outcome_raw), value = TRUE)
)

oa_col <- first_match(
  grep("other_allele", names(outcome_raw), value = TRUE)
)

pval_col <- first_match(
  grep("pval", names(outcome_raw), value = TRUE)
)

eaf_col <- first_match(
  grep("eaf", names(outcome_raw), value = TRUE)
)

required_outcome_cols <- c(
  snp_col,
  beta_col,
  se_col,
  ea_col,
  oa_col,
  pval_col
)

if (anyNA(required_outcome_cols)) {
  stop(
    paste0(
      "错误：outcome VCF 转换后的数据缺少必要字段。现有字段为：",
      paste(names(outcome_raw), collapse = ", ")
    )
  )
}

outcome_data <- data.frame(
  SNP = as.character(unlist(outcome_raw[[snp_col]])),
  beta.outcome =
    safe_numeric(unlist(outcome_raw[[beta_col]])),
  se.outcome =
    safe_numeric(unlist(outcome_raw[[se_col]])),
  effect_allele.outcome =
    as.character(unlist(outcome_raw[[ea_col]])),
  other_allele.outcome =
    as.character(unlist(outcome_raw[[oa_col]])),
  pval.outcome =
    safe_numeric(unlist(outcome_raw[[pval_col]])),
  outcome = "Validation_GCST90018808",
  id.outcome = "Validation_GCST90018808",
  stringsAsFactors = FALSE
)

if (!is.na(eaf_col)) {
  outcome_data$eaf.outcome <-
    safe_numeric(unlist(outcome_raw[[eaf_col]]))
}

outcome_data <- outcome_data[
  !duplicated(outcome_data$SNP),
  ,
  drop = FALSE
]

outcome_data <- outcome_data[
  !is.na(outcome_data$beta.outcome) &
    !is.na(outcome_data$se.outcome),
  ,
  drop = FALSE
]

rm(outcome_vcf, outcome_raw)
gc()

cat(
  paste0(
    "[",
    Sys.time(),
    "] 结局数据原位重建完毕，内存已释放！\n"
  )
)

# ----------------- 2. Find exposure files -----------------

mbqtl_files <- list.files(
  path = mbqtl_dir,
  pattern = "\\.summary\\.txt\\.gz$",
  full.names = TRUE
)

if (length(mbqtl_files) == 0L) {
  stop(
    paste0(
      "错误：在目录中没有找到 mbQTL 文件：",
      mbqtl_dir
    )
  )
}

analysis_summary <- list()

# ----------------- 3. Process each mbQTL exposure -----------------

for (file_path in mbqtl_files) {
  file_name <- basename(file_path)

  exposure_name <- gsub(
    "\\.summary\\.txt\\.gz$",
    "",
    file_name
  )

  output_dir <- file.path(
    output_base_dir,
    exposure_name
  )

  if (!dir.exists(output_dir)) {
    dir.create(output_dir, recursive = TRUE)
  }

  cat("\n======================================================\n")

  cat(
    paste0(
      "[",
      Sys.time(),
      "] 正在处理: ",
      exposure_name,
      "\n"
    )
  )

  temp_data <- tryCatch(
    fread(file_path),
    error = function(e) {
      cat(
        "  => [报错] 文件读取失败：",
        conditionMessage(e),
        "\n"
      )
      NULL
    }
  )

  if (is.null(temp_data)) {
    analysis_summary[[length(analysis_summary) + 1L]] <-
      make_status_summary(
        exposure_name,
        "exposure_file_read_failed"
      )

    next
  }

  required_exposure_cols <- c(
    "rsID",
    "beta",
    "SE",
    "eff.allele",
    "ref.allele",
    "P.weightedSumZ",
    "N"
  )

  missing_exposure_cols <-
    setdiff(
      required_exposure_cols,
      names(temp_data)
    )

  if (length(missing_exposure_cols) > 0L) {
    cat(
      "  => [报错] 缺少暴露数据字段：",
      paste(
        missing_exposure_cols,
        collapse = ", "
      ),
      "\n"
    )

    analysis_summary[[length(analysis_summary) + 1L]] <-
      make_status_summary(
        exposure_name,
        "missing_exposure_columns"
      )

    rm(temp_data)

    next
  }

  temp_filtered <- temp_data[
    is.finite(
      safe_numeric(temp_data$P.weightedSumZ)
    ) &
      safe_numeric(temp_data$P.weightedSumZ) < p_threshold,
    ,
    drop = FALSE
  ]

  if (nrow(temp_filtered) == 0L) {
    cat(
      "  => [跳过] P < 1e-5 阈值下无显著工具变量。\n"
    )

    analysis_summary[[length(analysis_summary) + 1L]] <-
      make_status_summary(
        exposure_name,
        "no_instruments_at_p_threshold"
      )

    rm(
      temp_data,
      temp_filtered
    )

    next
  }

  # 转换为 TwoSampleMR 标准暴露数据格式
  temp_filtered_df <- as.data.frame(temp_filtered)

  exp_data <- format_data(
    dat = temp_filtered_df,
    type = "exposure",
    snp_col = "rsID",
    beta_col = "beta",
    se_col = "SE",
    effect_allele_col = "eff.allele",
    other_allele_col = "ref.allele",
    pval_col = "P.weightedSumZ",
    samplesize_col = "N"
  )

  exp_data$exposure <- exposure_name
  exp_data$id.exposure <- exposure_name

  # 计算 F 值和 R2
  exp_data <- add_strength_metrics(
    exp_data,
    f_cutoff = f_threshold
  )

  candidate_strength_path <- file.path(
    output_dir,
    "candidate_instruments_with_F_and_R2.csv"
  )

  write_strength_table(
    exp_data,
    candidate_strength_path
  )

  analysis_summary[[length(analysis_summary) + 1L]] <-
    make_strength_summary(
      exposure_name,
      exp_data,
      stage = "p_selected_before_F_filter",
      status = "completed"
    )

  cat(
    "  => P 阈值筛选后 SNP 数量: ",
    nrow(exp_data),
    "\n"
  )

  cat(
    "  => P 阈值筛选后最小 F 值: ",
    ifelse(
      any(is.finite(exp_data$F_statistic)),
      format(
        min(
          exp_data$F_statistic,
          na.rm = TRUE
        ),
        digits = 6
      ),
      "NA"
    ),
    "\n"
  )

  # 默认过滤 F < 10 的弱工具变量
  if (apply_f_filter) {
    exp_data <- exp_data[
      is.finite(exp_data$F_statistic) &
        exp_data$F_statistic >= f_threshold,
      ,
      drop = FALSE
    ]

    cat(
      "  => F >= ",
      f_threshold,
      " 后 SNP 数量: ",
      nrow(exp_data),
      "\n",
      sep = ""
    )
  }

  if (nrow(exp_data) == 0L) {
    cat(
      "  => [跳过] F 阈值筛选后无工具变量。\n"
    )

    analysis_summary[[length(analysis_summary) + 1L]] <-
      make_status_summary(
        exposure_name,
        "no_instruments_after_F_filter"
      )

    rm(
      temp_data,
      temp_filtered,
      temp_filtered_df,
      exp_data
    )

    next
  }

  # ----------------- LD clumping -----------------

  exp_clumped <- tryCatch(
    ld_clump(
      dat = tibble(
        rsid = exp_data$SNP,
        pval = exp_data$pval.exposure,
        id = exp_data$id.exposure
      ),
      clump_kb = clump_kb,
      clump_r2 = clump_r2,
      clump_p = clump_p,
      bfile = bfile_path,
      plink_bin = plink_path
    ),
    error = function(e) {
      cat(
        "  => [报错] LD clumping 失败：",
        conditionMessage(e),
        "\n"
      )
      NULL
    }
  )

  if (
    is.null(exp_clumped) ||
      nrow(exp_clumped) == 0L
  ) {
    analysis_summary[[length(analysis_summary) + 1L]] <-
      make_status_summary(
        exposure_name,
        "ld_clumping_failed_or_empty"
      )

    rm(
      temp_data,
      temp_filtered,
      temp_filtered_df,
      exp_data,
      exp_clumped
    )

    next
  }

  exp_data_clumped <- exp_data %>%
    filter(
      SNP %in% exp_clumped$rsid
    )

  write_strength_table(
    exp_data_clumped,
    file.path(
      output_dir,
      "clumped_instruments_with_F_and_R2.csv"
    )
  )

  analysis_summary[[length(analysis_summary) + 1L]] <-
    make_strength_summary(
      exposure_name,
      exp_data_clumped,
      stage = "after_LD_clumping",
      status = "completed"
    )

  cat(
    "  => 独立 SNP 数量: ",
    nrow(exp_data_clumped),
    "\n"
  )

  # ----------------- Match outcome SNPs -----------------

  outcome_dat <- outcome_data %>%
    filter(
      SNP %in% exp_data_clumped$SNP
    )

  cat(
    "  => 匹配到结局 SNP 数量: ",
    nrow(outcome_dat),
    "\n"
  )

  if (nrow(outcome_dat) == 0L) {
    cat(
      "  => [跳过] 无交集 SNP。\n"
    )

    analysis_summary[[length(analysis_summary) + 1L]] <-
      make_status_summary(
        exposure_name,
        "no_exposure_outcome_SNP_overlap"
      )

    rm(
      temp_data,
      temp_filtered,
      temp_filtered_df,
      exp_data,
      exp_clumped,
      exp_data_clumped,
      outcome_dat
    )

    next
  }

  # ----------------- Harmonise data -----------------

  harmonized_data <- harmonise_data(
    exposure_dat = exp_data_clumped,
    outcome_dat = outcome_dat,
    action = 1
  )

  # 某些 TwoSampleMR 版本可能不会保留自定义字段，
  # 因此必要时重新计算 F 和 R2。
  if (!"F_statistic" %in% names(harmonized_data)) {
    harmonized_data <- add_strength_metrics(
      harmonized_data,
      f_cutoff = f_threshold
    )
  }

  final_instruments <- harmonized_data[
    !is.na(harmonized_data$mr_keep) &
      harmonized_data$mr_keep,
    ,
    drop = FALSE
  ]

  valid_snps <- nrow(final_instruments)

  cat(
    "  => 最终保留工具变量数: ",
    valid_snps,
    "\n"
  )

  write_strength_table(
    final_instruments,
    file.path(
      output_dir,
      "final_instruments_with_F_and_R2.csv"
    )
  )

  fwrite(
    as.data.table(harmonized_data),
    file.path(
      output_dir,
      "harmonized_data_with_F_and_R2.csv"
    )
  )

  analysis_summary[[length(analysis_summary) + 1L]] <-
    make_strength_summary(
      exposure_name,
      final_instruments,
      stage = "final_mr_instruments",
      status = if (
        valid_snps > 0L
      ) {
        "completed"
      } else {
        "no_harmonised_instruments"
      }
    )

  if (valid_snps == 0L) {
    rm(
      temp_data,
      temp_filtered,
      temp_filtered_df,
      exp_data,
      exp_clumped,
      exp_data_clumped,
      outcome_dat,
      harmonized_data,
      final_instruments
    )

    gc()

    next
  }

  # ----------------- MR analysis -----------------

  result <- tryCatch(
    mr(harmonized_data),
    error = function(e) {
      cat(
        "  => [报错] MR 主分析失败：",
        conditionMessage(e),
        "\n"
      )
      NULL
    }
  )

  if (
    is.null(result) ||
      nrow(result) == 0L
  ) {
    analysis_summary[[length(analysis_summary) + 1L]] <-
      make_status_summary(
        exposure_name,
        "mr_analysis_failed_or_empty"
      )

    rm(
      temp_data,
      temp_filtered,
      temp_filtered_df,
      exp_data,
      exp_clumped,
      exp_data_clumped,
      outcome_dat,
      harmonized_data,
      final_instruments,
      result
    )

    gc()

    next
  }

  het_test <- tryCatch(
    mr_heterogeneity(harmonized_data),
    error = function(e) {
      cat(
        "  => [警告] 异质性检验失败：",
        conditionMessage(e),
        "\n"
      )
      data.frame()
    }
  )

  pleio_test <- tryCatch(
    mr_pleiotropy_test(harmonized_data),
    error = function(e) {
      cat(
        "  => [警告] 水平多效性检验失败：",
        conditionMessage(e),
        "\n"
      )
      data.frame()
    }
  )

  fwrite(
    result,
    file.path(
      output_dir,
      "mr_results.csv"
    )
  )

  if (nrow(het_test) > 0L) {
    fwrite(
      het_test,
      file.path(
        output_dir,
        "heterogeneity_test.csv"
      )
    )
  }

  if (nrow(pleio_test) > 0L) {
    fwrite(
      pleio_test,
      file.path(
        output_dir,
        "pleiotropy_test.csv"
      )
    )
  }

  # ----------------- Plot results -----------------

  if (nrow(harmonized_data) > 1L) {
    suppressMessages(
      suppressWarnings({
        scatter_plot <- mr_scatter_plot(
          result,
          harmonized_data
        )[[1]]

        ggsave(
          file.path(
            output_dir,
            "scatter_plot.pdf"
          ),
          scatter_plot,
          width = 8,
          height = 6
        )

        res_single <- mr_singlesnp(
          harmonized_data
        )

        ggsave(
          file.path(
            output_dir,
            "forest_plot.pdf"
          ),
          mr_forest_plot(res_single)[[1]],
          width = 10,
          height = 8
        )

        ggsave(
          file.path(
            output_dir,
            "funnel_plot.pdf"
          ),
          mr_funnel_plot(res_single)[[1]],
          width = 8,
          height = 7
        )

        if (valid_snps > 2L) {
          leave_one_out <- mr_leaveoneout(
            harmonized_data
          )

          ggsave(
            file.path(
              output_dir,
              "leaveoneout_plot.pdf"
            ),
            mr_leaveoneout_plot(
              leave_one_out
            )[[1]],
            width = 9,
            height = 7
          )
        }
      })
    )
  }

  # ----------------- Release memory -----------------

  rm(
    temp_data,
    temp_filtered,
    temp_filtered_df,
    exp_data,
    exp_clumped,
    exp_data_clumped,
    outcome_dat,
    harmonized_data,
    final_instruments,
    result,
    het_test,
    pleio_test
  )

  gc()
}

# ----------------- 4. Write global F/R2 summary -----------------

if (length(analysis_summary) > 0L) {
  summary_table <- rbindlist(
    analysis_summary,
    fill = TRUE,
    use.names = TRUE
  )

  setcolorder(
    summary_table,
    c(
      "exposure",
      "stage",
      "status",
      "n_snp",
      "n_with_f",
      "n_f_ge_10",
      "min_F",
      "mean_F",
      "median_F",
      "max_F",
      "total_R2"
    )
  )

  fwrite(
    summary_table,
    file.path(
      output_base_dir,
      "all_exposures_F_R2_summary.csv"
    )
  )
}

cat(
  paste0(
    "\n[",
    Sys.time(),
    "] 全部菌群 mbQTL 队列分析完成！\n",
    "结果目录：",
    output_base_dir,
    "\n",
    "F 统计量计算：已启用；F 阈值：",
    f_threshold,
    "\n",
    "弱工具变量过滤：",
    apply_f_filter,
    "\n"
  )
)
