sceqtl_data_hg38$effect_allele.exposure <- sceqtl_data_hg38$effect_allele
sceqtl_data_hg38$other_allele.exposure <- sceqtl_data_hg38$other_allele

dat <- sceqtl_data_hg38
snp_add_eaf(dat,build = "38", pop = "EUR")

sceQTLdata$effect_allele.exposure <- sceQTLdata$effect_allele
sceQTLdata$other_allele.exposure <- sceQTLdata$other_allele
dat <- sceQTLdata
dat_eaf <- snp_add_eaf(dat,build = "38", pop = "EUR")
sceQTLdata <- dat_eaf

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
    print(paste0("seaching for No.", i, " SNP"))
    dat_i <- dat[i,]
    
    ext <- paste0("/variation/Homo_sapiens/",dat_i$SNP, "?content-type=application/json;pops=1")
    url <- paste(server, ext, sep = "")
    res <- httr::GET(url)
    
    # Converts http errors to R errors or warnings
    httr::stop_for_status(res)
    
    # Convert R objects from JSON
    res <- httr::content(res)
    res_pop <- jsonlite::fromJSON(jsonlite::toJSON(res))$populations
    
    # Filter query results based on population set
    res_pop <- try(res_pop[res_pop$population == pop,])
    if("try-error" %in% class(res_pop))
    {
      print(paste0("There is not information for population ",pop))
      queried_effect_allele <- "NR"
      queried_other_allele <- "NR"
      queried_eaf <- -1
    }
    else
    {
      if(nrow(res_pop)==0)
      {
        print(paste0("There is not information for population ",pop))
        queried_effect_allele <- "NR"
        queried_other_allele <- "NR"
        queried_eaf <- -1
      }
      else
      {
        queried_effect_allele <- res_pop[1,"allele"][[1]]
        queried_other_allele <- res_pop[2,"allele"][[1]]
        queried_eaf <- res_pop[1,"frequency"][[1]]    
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
    
    len_effect_allele <- nchar(effect_allele)
    len_other_allele <- nchar(other_allele)
    
    if(len_effect_allele==1&len_other_allele==1)
    {
      if((queried_effect_allele==effect_allele & queried_other_allele==other_allele)|
         (queried_effect_allele==other_allele & queried_other_allele==effect_allele))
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
        if((r_queried_effect_allele==effect_allele & r_queried_other_allele==other_allele)|
           (r_queried_effect_allele==other_allele & r_queried_other_allele==effect_allele))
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
    
    dat_i[name_output]
  })
  
  return(do.call(rbind, res_tab))
}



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
    res <- httr::GET(url)
    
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