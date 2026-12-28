# ==============================================================================
# Script Name: liftover_mbqtl_incremental.R
# Description: 批量将 mbQTL GWAS 汇总数据从 hg19 完美转换到 hg38 (增量跳过版)
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(GenomicRanges)
  library(rtracklayer)
})

print(paste0("开始坐标转换: ", Sys.time()))

input_dir <- "/data8/zengb/mbQTL/significant_mbQTL/normol_mbQTL/"
output_dir <- "/data8/zengb/mbQTL/significant_mbQTL/normol_mbQTL_hg38/"
if(!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

# 直接读取纯文本的 chain 文件
chain_file <- "/data8/zengb/mbQTL/significant_mbQTL/hg19ToHg38.over.chain"

print(">>> 正在加载 hg19 -> hg38 映射链...")
ch <- import.chain(chain_file)

mb_files <- list.files(path = input_dir, pattern = "\\.txt\\.gz$", full.names = TRUE)

for (file in mb_files) {
  file_name <- basename(file)
  
  # 提前定义输出路径，并检查文件是否已存在
  out_path <- paste0(output_dir, file_name)
  
  if (file.exists(out_path)) {
    print(paste0(">>> [跳过] 已存在目标文件，无需重复转换: ", file_name))
    next # 直接跳入下一次循环
  }
  
  print(paste0(">>> 正在转换: ", file_name))
  
  gwas <- fread(file) %>% as.data.frame()
  gwas_clean <- gwas %>% filter(!is.na(chr) & !is.na(bp))
  
  gr <- GRanges(
    seqnames = paste0("chr", gwas_clean$chr),
    ranges = IRanges(start = gwas_clean$bp, end = gwas_clean$bp)
  )
  
  mcols(gr) <- gwas_clean
  
  # 执行转换
  gr_hg38 <- liftOver(gr, ch)
  gwas_hg38 <- as.data.frame(unlist(gr_hg38))
  
  # 更新物理坐标
  gwas_final <- gwas_hg38 %>%
    mutate(
      chr = gsub("chr", "", seqnames),
      bp = start
    ) %>%
    select(all_of(colnames(gwas)))
  
  fwrite(gwas_final, out_path, sep = "\t", compress = "gzip")
  
  print(paste0("    -> 成功！保留了 ", round(nrow(gwas_final)/nrow(gwas)*100, 2), "% 的有效变异。"))
}

print(">>> 全部 mbQTL 坐标增量转换完成！")
