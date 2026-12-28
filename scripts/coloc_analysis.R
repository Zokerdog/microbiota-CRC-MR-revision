# =========================================================================
# 加载必要的 R 包
# =========================================================================
library(data.table)
library(dplyr)
library(tidyr)
library(stringr)
library(coloc)
library(locuscomparer)
library(httr)
library(jsonlite)

# =========================================================================
# 1. 环境与参数设置
# =========================================================================
setwd("/data8/zengb/mbQTL/Pancaner_crc_eQTL/")

out_dir <- "/data8/zengb/mbQTL/significant_mbQTL/sc_eQTL/25_11_4_result/"
if(!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

N_eQTL <- 286    # TCGA COAD 样本量
N_mbQTL <- 333285

# =========================================================================
# 2. 读取并处理 PancanQTL (eQTL) 数据
# =========================================================================
print("正在读取 eQTL 数据...")
eqtl_raw <- fread("COAD_tumor.cis_eQTL.txt") %>% as.data.frame()
colnames(eqtl_raw) <- c("snp_info", "gene_info", "beta", "t_stat", "p_value", "FDR")

eqtl_df <- eqtl_raw %>%
  separate(snp_info, into = c("SNP", "pos", "ref", "alt", "strand"), sep = ":", fill = "right") %>%
  separate(gene_info, into = c("GeneSymbol", "EntrezID"), sep = "\\|") %>%
  mutate(
    beta = as.numeric(beta),
    t_stat = as.numeric(t_stat),
    pval = as.numeric(p_value),
    se = abs(beta / t_stat), 
    varbeta = se^2,
    N = N_eQTL,
    effect_allele.exposure = alt,
    other_allele.exposure = ref
  ) %>%
  filter(!is.na(se) & SNP != "" & !duplicated(SNP))

gene_list <- unique(eqtl_df$GeneSymbol)
print(paste("共提取出", length(gene_list), "个待分析的基因。"))

# =========================================================================
# 3. 定义 MAF 查询函数 (提升打印频率，消除假死错觉)
# =========================================================================
snp_add_eaf <- function(dat, build = "38", pop = "EUR") {
  server <- ifelse(build == "37","http://grch37.rest.ensembl.org","http://rest.ensembl.org")
  pop <- paste0("1000GENOMES:phase_3:",pop)
  
  snp_reverse_base <- function(x) {
    x <- stringr::str_to_upper(x)
    switch(x,"A"="T","T"="A","C"="G","G"="C")
  }
  
  res_tab <- lapply(1:nrow(dat), function(i) {
    # 【改动】：每 10 个就汇报一次进度
    if(i %% 10 == 0) print(paste0("   -> API 请求进度: 已获取 ", i, " / ", nrow(dat), " 个 SNP..."))
    dat_i <- dat[i,]
    
    ext <- paste0("/variation/Homo_sapiens/", dat_i$SNP, "?content-type=application/json;pops=1")
    url <- paste(server, ext, sep = "")
    
    res <- tryCatch({ httr::GET(url) }, error = function(e) return(NULL))
    if(is.null(res) || httr::status_code(res) != 200) {
      dat_i$eaf.exposure <- NA
      dat_i$eaf <- NA
      return(dat_i)
    }
    
    res <- httr::content(res)
    res_pop <- jsonlite::fromJSON(jsonlite::toJSON(res))$populations
    res_pop <- try(res_pop[res_pop$population == pop,])
    
    if("try-error" %in% class(res_pop) || nrow(res_pop) == 0) {
      queried_effect_allele <- "NR"; queried_other_allele <- "NR"; queried_eaf <- -1
    } else {
      if(nrow(res_pop) >= 2) {
        queried_effect_allele <- res_pop[1,"allele"][[1]]
        queried_other_allele <- res_pop[2,"allele"][[1]]
        queried_eaf <- res_pop[1,"frequency"][[1]]
      } else {
        queried_effect_allele <- "NR"; queried_other_allele <- "NR"; queried_eaf <- -1
      }
    }
    
    effect_allele <- dat_i$effect_allele.exposure
    other_allele <- dat_i$other_allele.exposure
    
    if(queried_effect_allele == "NR" || queried_other_allele == "NR" || is.null(queried_effect_allele) || is.null(queried_other_allele)) {
      dat_i$eaf.exposure <- NA
      dat_i$eaf <- NA
    } else {
      len_effect_allele <- nchar(effect_allele)
      len_other_allele <- nchar(other_allele)
      
      if(len_effect_allele==1 & len_other_allele==1) {
        if(((queried_effect_allele == effect_allele & queried_other_allele == other_allele)|
            (queried_effect_allele == other_allele & queried_other_allele == effect_allele))) {
          dat_i$eaf.exposure <- ifelse(effect_allele == queried_effect_allele, queried_eaf, 1-queried_eaf)
          dat_i$eaf <- dat_i$eaf.exposure 
        } else {
          r_queried_effect_allele <- snp_reverse_base(queried_effect_allele)
          r_queried_other_allele <- snp_reverse_base(queried_other_allele)
          if(((r_queried_effect_allele == effect_allele & r_queried_other_allele == other_allele)|
              (r_queried_effect_allele == other_allele & r_queried_other_allele == effect_allele))) {
            dat_i$eaf.exposure <- ifelse(effect_allele == r_queried_effect_allele, queried_eaf, 1-queried_eaf)
            dat_i$eaf <- dat_i$eaf.exposure 
          } else {
            dat_i$eaf.exposure <- ifelse(effect_allele == queried_effect_allele, queried_eaf, 1-queried_eaf)
            dat_i$eaf <- dat_i$eaf.exposure 
          }
        }
      } else {
        short_allele <- ifelse(len_effect_allele==1, effect_allele, other_allele)
        short_allele_eaf <- ifelse(short_allele == queried_effect_allele, queried_eaf, 1-queried_eaf)
        dat_i$eaf.exposure <- ifelse(effect_allele == short_allele, short_allele_eaf, 1-short_allele_eaf)
        dat_i$eaf <- dat_i$eaf.exposure 
      }
    }
    return(dat_i)
  })
  return(do.call(rbind, res_tab))
}

# =========================================================================
# 4. 共定位循环与 MAF 全局缓存 (智能按需加载核心)
# =========================================================================
mb_dir <- "/data8/zengb/mbQTL/significant_mbQTL/normol_mbQTL_hg38/"
mb_files <- list.files(path = mb_dir, pattern = "\\.txt\\.gz$", full.names = TRUE)

result_total <- data.frame()

# 【创建全局 MAF 缓存库】
maf_cache <- data.frame(SNP = character(), MAF = numeric(), stringsAsFactors = FALSE)

for (j in 1:length(mb_files)) {
  gwas_file <- mb_files[j]
  gwas_id <- gsub('.summary.txt.gz', '', basename(gwas_file))
  print(paste0("\n>>> 正在处理第 ", j, "/", length(mb_files), " 个微生物 GWAS: ", gwas_id))
  
  # 读取当前 mbQTL 数据
  GWAS <- fread(gwas_file) %>% as.data.frame()
  GWAS <- GWAS %>%
    rename(SNP = rsID, beta_gwas = beta, se_gwas = SE, pval_gwas = P.weightedSumZ) %>%
    mutate(varbeta_gwas = se_gwas^2, N_gwas = N_mbQTL) %>%
    filter(!is.na(se_gwas) & SNP != "" & !duplicated(SNP))
  
  # 获取两个数据集全基因组水平的交集
  shared_all <- inner_join(eqtl_df, GWAS, by = "SNP")
  
  for (i in 1:length(gene_list)) {
    target_gene <- gene_list[i]
    
    # 提取当前基因的交集
    input_raw <- shared_all %>% filter(GeneSymbol == target_gene)
    
    # 门槛 1：如果基础重叠少于 30 个，直接跳过，绝不浪费时间查 API！
    if (nrow(input_raw) < 30) { next }
    
    # -------- 智能查漏补缺 MAF --------
    # 检查哪些 SNP 还没有在缓存库里
    missing_snps_df <- input_raw %>% 
      filter(!(SNP %in% maf_cache$SNP)) %>% 
      distinct(SNP, effect_allele.exposure, other_allele.exposure)
    
    # 只有存在缺失时才触发 API，且只查这几个确实需要的 SNP
    if (nrow(missing_snps_df) > 0) {
      print(paste0("【系统】基因为 ", target_gene, "，重叠 SNP 有 ", nrow(input_raw), " 个，准备向 API 查询 ", nrow(missing_snps_df), " 个缺失的 MAF..."))
      
      new_maf_raw <- snp_add_eaf(missing_snps_df, build = "38", pop = "EUR")
      new_maf <- new_maf_raw %>%
        filter(!is.na(eaf.exposure)) %>%
        mutate(MAF = ifelse(eaf.exposure < 0.5, eaf.exposure, 1 - eaf.exposure)) %>%
        select(SNP, MAF)
      
      # 将新获取的数据合并到缓存库中，下一个基因/菌遇到同样的 SNP 就直接白嫖
      maf_cache <- rbind(maf_cache, new_maf)
    }
    
    # 将 MAF 合并进当前输入流
    input <- inner_join(input_raw, maf_cache, by = "SNP")
    input <- input %>% filter(!is.na(MAF))
    
    # 门槛 2：去除 MAF 缺失的行后，依然要大于 30 个
    if (nrow(input) < 30) { next }
    
    # 执行 coloc
    res <- tryCatch({
      coloc.abf(
        dataset1 = list(snp = input$SNP, pvalues = input$pval, type = "quant", 
                        beta = input$beta, varbeta = input$varbeta, N = input$N, MAF = input$MAF),
        dataset2 = list(snp = input$SNP, pvalues = input$pval_gwas, type = "quant", 
                        beta = input$beta_gwas, varbeta = input$varbeta_gwas, N = input$N_gwas, MAF = input$MAF),
        p1 = 1e-04, p2 = 1e-04, p12 = 1e-05
      )
    }, error = function(e) return(NULL))
    
    if (is.null(res)) { next }
    
    res_coloc <- data.frame(
      nsnps = res$summary["nsnps"],
      PPH0  = res$summary["PP.H0.abf"],
      PPH1  = res$summary["PP.H1.abf"],
      PPH2  = res$summary["PP.H2.abf"],
      PPH3  = res$summary["PP.H3.abf"],
      PPH4  = res$summary["PP.H4.abf"],
      Gene  = target_gene,
      GWAS  = gwas_id
    )
    result_total <- rbind(result_total, res_coloc)
    
    if (res$summary["PP.H4.abf"] > 0.5) {
      gwas_fn <- input[, c('SNP', 'pval_gwas')]; colnames(gwas_fn) <- c('rsid', 'pval')
      eqtl_fn <- input[, c('SNP', 'pval')]; colnames(eqtl_fn) <- c('rsid', 'pval')
      
      pdf_path <- file.path(out_dir, paste0(target_gene, '-', gwas_id, '.pdf'))
      pdf(pdf_path, width = 10, height = 8) 
      tryCatch({
        print(locuscompare(in_fn1 = gwas_fn, in_fn2 = eqtl_fn, 
                           title1 = gwas_id, title2 = target_gene, genome = "hg19"))
      }, error = function(e) { message(paste("绘图失败:", target_gene)) })
      dev.off() 
    }
  }
}

write.csv(result_total, file = file.path(out_dir, "CRC_eQTL_mbQTL_coloc_results.csv"), row.names = FALSE)
print("恭喜！所有共定位分析已全部结束并保存！")