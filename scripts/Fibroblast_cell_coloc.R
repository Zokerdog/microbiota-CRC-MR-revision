library(plyr)
library(dplyr)
library(stringr)
library(data.table)
library(tidyr)
library(VariantAnnotation)
library(gwasglue)
library(S4Vectors)
library(coloc)
library(locuscomparer)
library(TwoSampleMR)

setwd("/data8/zengb/mbQTL/significant_mbQTL/sc_eQTL/sc_eQTL/")
eqtl<-fread('Fibroblast_cell_eqtl.csv') %>% as.data.frame()
eqtl_total<-eqtl
####补ref和alt####
library(biomaRt)

# 连接Ensembl数据库
ensembl <- useEnsembl(biomart = "snps", 
                      dataset = "hsapiens_snp")
# 获取唯一的variantId列表
unique_snps <- unique(eqtl_total$variantId)

# 分批处理，避免查询过多SNP
get_alleles_in_batches <- function(snp_list, batch_size = 500) {
  all_results <- data.frame()
  
  for(i in seq(1, length(snp_list), batch_size)) {
    batch <- snp_list[i:min(i + batch_size - 1, length(snp_list))]
    
    batch_results <- getBM(
      attributes = c('refsnp_id', 'allele', 'chr_name', 'chrom_start', 'chrom_end'),
      filters = 'snp_filter', 
      values = batch,
      mart = ensembl
    )
    
    # 分离等位基因
    if(nrow(batch_results) > 0) {
      # 确保chr_name是字符型
      batch_results$chr_name <- as.character(batch_results$chr_name)
      batch_results <- batch_results %>%
        separate(allele, into = c("ref", "alt"), sep = "/", remove = FALSE)
      
      all_results <- bind_rows(all_results, batch_results)
    }
    cat("Processed", min(i + batch_size - 1, length(snp_list)), "of", length(snp_list), "SNPs\n")
  }
  
  return(all_results)
}

# 获取等位基因信息
snp_alleles <- get_alleles_in_batches(unique_snps)

eqtl_with_alleles <- eqtl_total %>%
  mutate(chrom = as.character(chrom)) %>%
  left_join(snp_alleles, by = c("variantId" = "refsnp_id", "chrom" = "chr_name"))


# 在调用 snp_add_eaf 前添加数据清理步骤
eqtl_with_alleles <- eqtl_with_alleles %>%
  filter(!is.na(alt) & !is.na(ref)) %>%
  filter(alt != "" & ref != "") %>%
  filter(nchar(alt) > 0 & nchar(ref) > 0)

# 移除任何可能包含NA的行
eqtl_with_alleles <- eqtl_with_alleles[complete.cases(eqtl_with_alleles[, c("alt", "ref")]), ]


####补MAF####
# 定义函数（放在循环外部，避免重复定义）
###不需要转换版本
snp_add_eaf <- function(dat, build = "38", pop = "EUR")
{
  stopifnot(build %in% c("37","38"))
  stopifnot("SNP" %in% names(dat))
  
  # Create and get a url
  server <- ifelse(build == "37","http://grch37.rest.ensembl.org","http://rest.ensembl.org")
  pop <- paste0("1000GENOMES:phase_3:",pop)
  
  snp_reverse_base <- function(x)
  {
    x <- stringr::str_to_upper(x)
    stopifnot(x %in% c("A","T","C","G"))
    switch(x,"A"="T","T"="A","C"="G","G"="C")
  }
  
  res_tab <- lapply(1:nrow(dat), function(i)
  {
    print(paste0("searching for No.", i, " SNP: ", dat[i, "SNP"]))
    dat_i <- dat[i,]
    
    ext <- paste0("/variation/Homo_sapiens/", dat_i$SNP, "?content-type=application/json;pops=1")
    url <- paste(server, ext, sep = "")
    res <- httr::GET(url, httr::timeout(60))
    # Converts http errors to R errors or warnings
    httr::stop_for_status(res)
    
    # Convert R objects from JSON
    res <- httr::content(res)
    res_pop <- jsonlite::fromJSON(jsonlite::toJSON(res))$populations
    
    # Filter query results based on population set
    res_pop <- try(res_pop[res_pop$population == pop,])
    if("try-error" %in% class(res_pop) || nrow(res_pop) == 0)
    {
      print(paste0("No population information for ", dat_i$SNP, " in population ", pop))
      queried_effect_allele <- "NR"
      queried_other_allele <- "NR"
      queried_eaf <- -1
    }
    else
    {
      # 确保我们有两个等位基因
      if(nrow(res_pop) >= 2) {
        queried_effect_allele <- res_pop[1,"allele"][[1]]
        queried_other_allele <- res_pop[2,"allele"][[1]]
        queried_eaf <- res_pop[1,"frequency"][[1]]
      } else {
        print(paste0("Insufficient allele information for ", dat_i$SNP))
        queried_effect_allele <- "NR"
        queried_other_allele <- "NR"
        queried_eaf <- -1
      }
    }
    
    effect_allele <- ifelse("effect_allele.exposure" %in% names(dat),
                            dat_i$effect_allele.exposure,
                            dat_i$effect_allele)
    
    other_allele <- ifelse("effect_allele.exposure" %in% names(dat),
                           dat_i$other_allele.exposure,
                           dat_i$other_allele)
    
    if("effect_allele.exposure" %in% names(dat))
    {
      name_output <- unique(c(names(dat), "eaf.exposure","reliability.exposure"))
    }
    else
    {
      name_output <- unique(c(names(dat), "eaf","reliability.exposure"))
    }
    
    # 检查是否获取到了有效的等位基因信息
    if(queried_effect_allele == "NR" || queried_other_allele == "NR" || 
       is.null(queried_effect_allele) || length(queried_effect_allele) == 0 ||
       is.null(queried_other_allele) || length(queried_other_allele) == 0)
    {
      dat_i$eaf.exposure <- NA
      dat_i$eaf <- NA
      dat_i$reliability.exposure <- "low"
      print(paste0("Skipping SNP ", dat_i$SNP, " due to missing allele information"))
    }
    else
    {
      len_effect_allele <- nchar(effect_allele)
      len_other_allele <- nchar(other_allele)
      
      if(len_effect_allele==1&len_other_allele==1)
      {
        # 添加额外的检查，确保等位基因不为空
        if(!is.null(queried_effect_allele) && length(queried_effect_allele) > 0 &&
           !is.null(queried_other_allele) && length(queried_other_allele) > 0 &&
           ((queried_effect_allele == effect_allele & queried_other_allele == other_allele)|
            (queried_effect_allele == other_allele & queried_other_allele == effect_allele)))
        {
          dat_i$eaf.exposure <- ifelse(effect_allele == queried_effect_allele,
                                       queried_eaf,
                                       1-queried_eaf)
          dat_i$eaf <- dat_i$eaf.exposure 
          dat_i$reliability.exposure <- "high"
        }
        else
        {
          r_queried_effect_allele <- snp_reverse_base(queried_effect_allele)
          r_queried_other_allele <- snp_reverse_base(queried_other_allele)
          
          # 添加额外的检查
          if(!is.null(r_queried_effect_allele) && length(r_queried_effect_allele) > 0 &&
             !is.null(r_queried_other_allele) && length(r_queried_other_allele) > 0 &&
             ((r_queried_effect_allele == effect_allele & r_queried_other_allele == other_allele)|
              (r_queried_effect_allele == other_allele & r_queried_other_allele == effect_allele)))
          {
            dat_i$eaf.exposure <- ifelse(effect_allele == r_queried_effect_allele,
                                         queried_eaf,
                                         1-queried_eaf)
            dat_i$eaf <- dat_i$eaf.exposure 
            dat_i$reliability.exposure <- "high"
          }
          else
          {
            dat_i$eaf.exposure <- ifelse(effect_allele == queried_effect_allele,
                                         queried_eaf,
                                         1-queried_eaf)
            dat_i$eaf <- dat_i$eaf.exposure 
            dat_i$reliability.exposure <- "low"
          }
        }
      }
      else
      {
        # To identify the potential DEL/ INS
        short_allele <- ifelse(len_effect_allele==1,
                               effect_allele,
                               other_allele)
        short_allele_eaf <- ifelse(short_allele == queried_effect_allele, 
                                   queried_eaf, 
                                   1-queried_eaf)
        dat_i$eaf.exposure <- ifelse(effect_allele == short_allele,
                                     short_allele_eaf,
                                     1-short_allele_eaf)
        dat_i$eaf <- dat_i$eaf.exposure 
        dat_i$reliability.exposure <- "low"
      }
    }
    
    dat_i[name_output]
  })
  
  return(do.call(rbind, res_tab))
}


#write.csv(eqtl_with_alt_eaf,"CD4_T_cell_eqtl_with_maf.csv",row.names = FALSE)
eqtl_with_alleles$n<-333285
genelist <-eqtl_with_alleles %>% filter(!duplicated(geneName))
eqtlID<- genelist$`Gene stable ID`#依次输入eqtl数据的ID
Gene_name<-genelist$`geneName` #依次输入eqtl数据对应的基因名
Chr<-genelist$`Chromosome/scaffold name` #依次输入eqtl数据对应的基因的染色体号
Pos_start<-genelist$`Gene start (bp)`
Pos_end<-genelist$`Gene end (bp)`
span<-1000000 #共定位

####读取mbQTL####
mb_files <- list.files(
  path = "/data8/zengb/mbQTL/significant_mbQTL/normol_mbQTL/",
  pattern = "\\.txt\\.gz$",
  full.names = TRUE,
  recursive = FALSE
)
GWASID<-gsub('/data8/zengb/mbQTL/significant_mbQTL/normol_mbQTL/','',mb_files)
GWASID<-gsub('.summary.txt.gz','',GWASID)
GWASID<-gsub('/','',GWASID)


result_total<-data.frame()
for (j in c(1:length(GWASID))) {
  
  GWAS <- fread(mb_files[j]) %>% as.data.frame()
  GWAS <- format_data(
    dat = GWAS,
    type = "outcome",
    header = TRUE,
    phenotype_col = "phenotype",
    snp_col = "rsID",
    beta_col = "beta",
    se_col = "SE",
    effect_allele_col = "eff.allele",
    other_allele_col = "ref.allele",
    #eaf_col = "EAF",
    pval_col = "P.weightedSumZ",
    samplesize_col = "N",
    chr_col = "chr",
    pos_col = "bp"
  )
  GWAS$varbeta<-GWAS$se.outcome^2
  
  result<-data.frame()
  for (i in c(1:length(eqtlID))) {
    eqtl <-eqtl_with_alleles[which(eqtl_with_alleles$`Gene stable ID`==eqtlID[i]),]
    #### MAF获取####
    eqtl$effect_allele.exposure <- eqtl$alt
    eqtl$other_allele.exposure <- eqtl$ref
    eqtl$SNP <- eqtl$variantId
    dat <- eqtl
    
    TEST0 <- try(eqtl_with_alt_eaf <- snp_add_eaf(dat,build = "38", pop = "EUR"))
    if ('try-error' %in% class(TEST0)){
      next
    }
    #write.csv(dat_eaf,file = "dat_eaf.csv",row.names = T)
    eqtl_with_alt_eaf$MAF <- ifelse(eqtl_with_alt_eaf$eaf.exposure<0.5,eqtl_with_alt_eaf$eaf.exposure,1-eqtl_with_alt_eaf$eaf.exposure)
    
    # 找出MAF为NA的SNP
    na_maf_snps <- eqtl_with_alt_eaf$SNP[is.na(eqtl_with_alt_eaf$MAF)]
    # 从数据集中移除这些SNP
    if(length(na_maf_snps) > 0) {
      cat("移除", length(na_maf_snps), "个MAF为NA的SNP:", paste(na_maf_snps, collapse = ", "), "\n")
      
      eqtl_with_alt_eaf <- eqtl_with_alt_eaf[!is.na(eqtl_with_alt_eaf$MAF) & !eqtl_with_alt_eaf$SNP %in% na_maf_snps, ]
    }
    
    if (nrow(eqtl_with_alt_eaf) == 0) {
      cat("警告: 基因", eqtlID[i], "没有可用的SNP，跳过\n")
      next
    }
    eqtl <- format_data(
      dat = eqtl_with_alt_eaf,
      type = "outcome",
      header = TRUE,
      phenotype_col = "phenotype",
      snp_col = "variantId",
      beta_col = "beta",
      se_col = "se",
      effect_allele_col = "effect_allele.exposure",
      other_allele_col = "other_allele.exposure",
      eaf_col = "eaf.exposure",
      pval_col = "pValue",
      samplesize_col = "n",
      chr_col = "chrom",
      pos_col = "position"
    )
    eqtl$varbeta<-eqtl$se.outcome^2
    
    eqtl$maf<-ifelse(eqtl$eaf.outcome < 0.5, 
                     eqtl$eaf.outcome,
                     1 - eqtl$eaf.outcome)
    eqtl<-eqtl %>% filter(chr.outcome==Chr[i] & pos.outcome>Pos_start[i]-span & pos.outcome<Pos_end[i]+span)
    
    input <- merge(eqtl, GWAS, by.x="SNP", by.y="SNP", all=FALSE, suffixes=c("_eqtl","_GWAS"))
    if (nrow(input)==0){
      next
    }
    
    input <- input %>% filter(SNP != ""& !duplicated(SNP) & SNP != ".")
    input <- subset(input, beta.outcome_eqtl!= 'NA')
    input <- subset(input, beta.outcome_GWAS!= 'NA')
    input <- subset(input, maf!= 'NA')
    
    TEST1 <- try(res <- coloc.abf(dataset1=list(snp=input$SNP, pvalues=input$pval.outcome_eqtl, type="quant", beta=input$beta.outcome_eqtl, varbeta=input$varbeta_eqtl,
                                                N=input$samplesize.outcome_eqtl, MAF=input$maf),
                                  dataset2=list(snp=input$SNP, pvalues=input$pval.outcome_GWAS, type="quant", beta=input$beta.outcome_GWAS, varbeta=input$varbeta_GWAS,
                                                N=input$samplesize.outcome_GWAS, MAF=input$maf),
                                  p1 = 1e-04, p2 = 1e-04, p12 = 1e-05, MAF=input$maf))
    if ('try-error' %in% class(TEST1)){
      next
    }
    res_coloc<-data.frame(nsnp=res[["summary"]][["nsnps"]],
                          PPH0=res[["summary"]][["PP.H0.abf"]],
                          PPH1=res[["summary"]][["PP.H1.abf"]],
                          PPH2=res[["summary"]][["PP.H2.abf"]],
                          PPH3=res[["summary"]][["PP.H3.abf"]],
                          PPH4=res[["summary"]][["PP.H4.abf"]],
                          eqtl=eqtlID[i],
                          Gene=Gene_name[i],
                          GWAS=GWASID[j])
    result<-rbind(res_coloc,result)
    setwd('/data8/zengb/mbQTL/significant_mbQTL/sc_eQTL/Fibroblast_cell_result')
    gwas_fn <- input[,c('SNP','pval.outcome_GWAS')] 
    colnames(gwas_fn)<-c('rsid','pval') 
    eqtl_fn <-input[c('SNP','pval.outcome_eqtl')] 
    colnames(eqtl_fn)<-c('rsid','pval') 
    pdf(paste0(Gene_name[i],'-',GWASID[j],'.pdf'), width=10, height=8) 
    TEST2<-try(print(locuscompare(in_fn1= gwas_fn, in_fn2= eqtl_fn, title1= GWASID[j], title2 =eqtlID[i], genome = "hg19")))
    if('try-error'%in% class(TEST2)) {
      dev.off()
      next}
    dev.off() 
    print(paste0("------已经做完 ", i, " 个基因------"))
  }
  
  result_total<-rbind(result_total,result)
  filename <- paste0("/data8/zengb/mbQTL/significant_mbQTL/sc_eQTL/Fibroblast_cell_result/Fibroblast_cell_",GWASID[j],"_result.csv")
  write.csv(result,file = filename)
  print(paste0("------已经做完 ", j, " 个菌------"))
  
}

write.csv(result_total, file="共定位结果.csv",row.names=FALSE)
