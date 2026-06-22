# ------------------------------------------------------------------------------
# 1 Load samples and Quality control
# ------------------------------------------------------------------------------

# This script assumes that all required input files are available locally.
# Input/output directories must be specified by the user.

# Input files:
# 1. Marine sedaDNA data (marine_data/...file01...xlsx)
# 2. Lake sedaDNA data (lake_data/combined...csv)

# ------------------------------------------------------------------------------

rm(list=ls())

library(tidyverse)
library(openxlsx)

### GENERAL SETTINGS ####
{
  # set working directories:
  inputpath  <- "C:/Users/holu001/Desktop/core_lake_marine/"
  outputpath <- "C:/Users/holu001/Desktop/core_lake_marine/out/"
  
  marine_core <- c("SO201-2-12KL", "SO202-18-3-6") 
  
  select_lake <- c("Salmon Lake_EN22502","E5_E5","Ilirney_16-KP-01-L02-Long3",
                   "Emanda_Co1412","Bilyakh_PG1755","Rauchuagytgyn_EN18218",
                   "Ulu_EN21103","Ilirney_EN18208","Levinson-Lessing_Co1401")
  
  age_threshold <- 26000
}

### 1 Reads in 2 marine cores ####
{
  # create new data frame
  reads_marine <- data.frame(
    core = character(),
    scientific_name = character(),
    best_family = character(),
    counts = numeric(),
    age = numeric(),
    depth = numeric(),
    stringsAsFactors = FALSE
  )
  
  for(i in marine_core){
    
    # load seq data
    dat_file <- list.files(path = paste0(inputpath, "marine_data/"), pattern = i)
    dat <- read.xlsx(paste0(inputpath, "marine_data/", dat_file), sheet="Sheet 1", colNames=TRUE, skipEmptyRows=TRUE)
    
    # load age depth
    age_file <- list.files(path = paste0(inputpath, "Agefiles/"), pattern = i)
    age_depth <- read.xlsx(paste0(inputpath,"Agefiles/", age_file), sheet="Sheet1", colNames=TRUE, skipEmptyRows=TRUE)
    
    # extract sequence, family, samples and blanks:
    sampleid <- names(select(dat, contains("sample:")))
    cols_need <- c("NUC_SEQ", "scientific_name", "best_family", sampleid) 
    id1_need  <- dat[, cols_need] 
    
    # -------------------------------------------------------------------------------------------------
    
    # remove blanks:
    id1_samples <- id1_need[, !(grepl("blank", colnames(id1_need)))]
    
    # replace any NA with 0:
    id1_count <- id1_samples[-c(1:which(names(id1_samples) == "best_family"))]
    id1_count[is.na(id1_count)] <- 0
    
    cat("\n",paste0("### Sum of all counts: ", sum(id1_count[ ,-c(1:3)])," ###"),"\n","\n")

    # -------------------------------------------------------------------------------------------------
    
    # extract the Extraction_number and set them as column names:
    colna_extract <- unlist(lapply(strsplit(split="_", names(id1_count)),function(x)return(x[4])))  # the extraction number is the forth element after splitting up the sample name
    colnames(id1_count) <- colna_extract
    
    # make the column names unique (for identifying replicates):
    colnames(id1_count) <- make.unique(as.character(names(id1_count)), sep = "_")
    names(id1_count)
    
    # connect the samples names with the extraction number:
    sample_extraction_tab <- data.frame(sample_name = names(id1_samples[,-c(1:3)]), orig_name = names(id1_count))
    
    # sort column names:
    id1_count_sort <- id1_count %>% select(sort(names(.)))
    
    # attach sequence and scientific_name:
    id1_sort <- cbind(id1_samples[c(1:which(names(id1_samples) == "best_family"))], id1_count_sort)
    
    # remove sequences with total count = 0:
    id1_sort_done <- id1_sort[apply(id1_sort[ ,-c(1:which(names(id1_sort) == "best_family"))], 1, function(x) !all(x==0)), ]
    
    # remove sequences with scientific_name == NA or best_family == NA:
    final <- id1_sort_done[complete.cases(id1_sort_done[ ,c(which(names(id1_sort_done) == "scientific_name"),which(names(id1_sort_done) == "best_family"))]), ] 
    
    # check if there are still NA in the dataframe (needs to be "integer(0)" if everything is ok):
    which(is.na(final))
    
    rm(id1_count)
    rm(id1_count_sort)
    rm(id1_need)
    rm(id1_samples)
    rm(id1_sort)
    rm(id1_sort_done)
    
    long.final <- final %>%
      pivot_longer(-c(1:3),
                   names_to = "Extraction_number",
                   values_to = "Counts")
    
    long.final$Extraction_number <- unlist(lapply(strsplit(split="_", long.final$Extraction_number),function(x)return(x[1])))
    
    # connect table with age-depth information:
    long.final_ad <- left_join(long.final, unique(age_depth[ ,c(3,6,7)]), by = "Extraction_number")
    long.final_ad <- unique(long.final_ad)
    
    colnames(long.final_ad)[6:7] <- c("depth", "age")
    
    long.final_ad$depth <- as.numeric(long.final_ad$depth)
    long.final_ad$age <- as.numeric(long.final_ad$age)
    
    # reads from final:
    reads_scientific_age <- long.final_ad %>% 
      select(-NUC_SEQ, -Extraction_number) %>% 
      group_by(age, scientific_name) %>% 
      mutate(reads = sum(Counts)) %>% 
      ungroup() %>%
      mutate(core = i) %>%
      select(core, scientific_name, best_family, age, depth, reads) %>%
      distinct() %>%
      arrange(age)
    
    # -------------------------------------------------------------------------------------------------
    
    reads_marine <- rbind(reads_marine, reads_scientific_age)
  }
  
  rm(age_depth, dat, final, long.final, long.final_ad, reads_scientific_age, sample_extraction_tab)
}  

### 2 Reads in lake cores ####
{
  lake_cores_dat <- read_csv(paste0(inputpath, "lake_data/combined_metabarcoding_dataset_sequences_orig_ages_longformat.csv"))
  
  seq_sample_count <- lake_cores_dat %>%
    select(core, sample_name, Extraction_number, age, depth) %>%
    group_by(core, age) %>%
    mutate(duplicates = n_distinct(sample_name)) %>%
    filter(duplicates > 1) %>%
    distinct()
  
  seq_sample_count
  
  lake_cores_unique_age <- lake_cores_dat %>%
    mutate(age = if_else(sample_name == "ESF032_258_3741", 3741.1, age)) %>%
    mutate(age = if_else(sample_name == "EJF103-G_283_3741", 3741.2, age))
  
  seq_sample_count <- lake_cores_unique_age %>%
    select(core, sample_name, Extraction_number, age, depth) %>%
    group_by(core, age) %>%
    mutate(duplicates = n_distinct(sample_name)) %>%
    filter(duplicates > 1) %>%
    distinct()
  
  seq_sample_count
  
  rm(seq_sample_count)
  
  reads_lake <- lake_cores_unique_age %>%
    select(lake_name, core, scientific_name, best_family, counts, age, depth) %>%
    unite("core", lake_name, core, sep = "_", remove = TRUE) %>%
    group_by(core, age, scientific_name) %>% 
    mutate(reads = sum(counts)) %>% 
    ungroup() %>% 
    select(-counts) %>%
    distinct() %>%
    arrange(age)
  
  rm(lake_cores_dat)
  rm(lake_cores_unique_age)
  
  ### SELECT LAKE ###
  reads_lake <- reads_lake %>%
    filter(core %in% select_lake)
  
  # remove samples with age < 0
  reads_lake <- reads_lake %>% filter(age >= 0)
  
  # filter old samples
  reads_lake <- reads_lake %>% filter(age <= age_threshold)
} 

### 3 Sample quality control ####
{
  sum_reads_richness <- rbind(reads_marine, reads_lake) %>%
    group_by(core, age) %>%
    summarise(total_reads = sum(reads),
              richness = sum(reads > 0),
              .groups = "drop") %>%
    filter(total_reads > 0) %>%
    arrange(richness)
  
  write_csv(sum_reads_richness, paste0(inputpath, "/sum_reads_richness.csv"))
  
  summary(sum_reads_richness$total_reads)
  summary(sum_reads_richness$richness)
  
  quantile(sum_reads_richness$total_reads, c(0.01, 0.05, 0.1, 0.2))
  # 1%       5%        10%       20% 
  # 30223.1  64947.3   92515.4   128867.8
  quantile(sum_reads_richness$richness, c(0.01, 0.05, 0.1, 0.2))  
  # 1%    5%    10%   20% 
  # 10.64 20.00 27.00 34.00 

  nrow(sum_reads_richness %>% filter(richness < 20))  # 20 samples are removed
  nrow(sum_reads_richness %>% filter(richness < 10))  # 5 samples are removed
  nrow(sum_reads_richness %>% filter(richness < 5))   # no sample is removed
}

### final QC: richness >= 10 ###
{
  keep_samples <- sum_reads_richness %>%
    filter(richness >= 10) %>%
    distinct(core, age)
  
  reads_marine_qc <- reads_marine %>%
    semi_join(keep_samples, by = c("core", "age"))
  
  reads_lake_qc <- reads_lake %>%
    semi_join(keep_samples, by = c("core", "age"))

  write_csv(reads_marine_qc, paste0(inputpath, "/reads_marine_qc_richness10.csv"))
  write_csv(reads_lake_qc, paste0(inputpath, "/reads_lake_qc_richness10.csv"))
}