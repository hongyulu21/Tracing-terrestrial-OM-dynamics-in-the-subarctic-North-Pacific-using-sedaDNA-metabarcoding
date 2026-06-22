# ------------------------------------------------------------------------------
# 3 Standardize read counts using SRS
# ------------------------------------------------------------------------------

# This script assumes that all required input files are available locally.
# Input/output directories must be specified by the user.

# Input files:
# 1. Summary info of reads and richness per sample (sum_reads_richness.csv)
# 2. Marine QC-filtered reads data (reads_marine_qc_richness10.csv)
# 3. Lake QC-filtered reads data (reads_lake_qc_richness10.csv)

# ------------------------------------------------------------------------------

rm(list=ls())

library(tidyverse)
library(SRS)

### GENERAL SETTINGS ###
{
  # set working directories:
  inputpath  <- "YOUR_INPUT_DIRECTORY/"
  outputpath <- "YOUR_OUTPUT_DIRECTORY/"
  
  marine_core <- c("SO201-2-12KL", "SO202-18-3-6")
  
  lake_core  <- c("Salmon Lake_EN22502","E5_E5","Ilirney_16-KP-01-L02-Long3",
                   "Emanda_Co1412","Bilyakh_PG1755","Rauchuagytgyn_EN18218",
                   "Ulu_EN21103","Ilirney_EN18208","Levinson-Lessing_Co1401")
}

### 1 Load data with quality control and print summary info ####
{
  # load reads table
  sum_reads_richness <- read.csv(paste0(inputpath, "sum_reads_richness.csv"))
  sum_reads_richness_qc <- sum_reads_richness %>% filter(richness >= 10)
  
  reads_marine_qc <- read.csv(paste0(inputpath, "/reads_marine_qc_richness10.csv"))
  reads_lake_qc <- read.csv(paste0(inputpath, "/reads_lake_qc_richness10.csv"))
  
  all_reads_wide <- rbind(reads_marine_qc, reads_lake_qc) %>%
    mutate(sample_id = paste(core, age, sep = "__")) %>%
    select(sample_id, scientific_name, reads) %>%
    pivot_wider(names_from = scientific_name,
                values_from = reads,
                values_fill = 0) %>%
    column_to_rownames("sample_id")
  
  # summarise info
  {
    for (mc in marine_core) {
      sum_info <- sum_reads_richness %>% 
        filter(core == mc) %>%
        summarise(core = mc,
                  med_reads = median(total_reads),
                  min_reads = min(total_reads),
                  max_reads = max(total_reads),
                  n_sample = n())
      print(sum_info)
      rm(sum_info)
    }
    
    for (lc in lake_core) {
      sum_info <- sum_reads_richness %>% 
        filter(core == lc) %>%
        summarise(core = lc,
                  med_reads = median(total_reads),
                  min_reads = min(total_reads),
                  max_reads = max(total_reads),
                  n_sample = n())
      print(sum_info)
      rm(sum_info)
    }
    
    lake_detected <- reads_lake_qc %>%
      filter(reads > 0) %>%
      distinct(scientific_name)
    
    marine_detected <- reads_marine_qc %>%
      filter(reads > 0) %>%
      distinct(scientific_name)
    
    shared <- intersect(lake_detected$scientific_name,
                        marine_detected$scientific_name)
    
    n_lake   <- nrow(lake_detected)
    n_marine <- nrow(marine_detected)
    n_shared <- length(shared)
    
    print(paste0("marine inventory = ", n_marine, " taxa"))
    print(paste0("lake inventory = ", n_lake, " taxa"))
    print(paste0(n_shared, " taxa are shared"))
  }
}
# ------------------------------------------------------------------------------

### 2 SRS ####
{
  # Determine SRS depth (minimum sequencing depth among marine samples)
  N_all <- min(sum_reads_richness_qc$total_reads)
  
  N_marine <- sum_reads_richness_qc %>%
    filter(core %in% marine_core) %>%
    pull(total_reads) %>%
    min(na.rm = TRUE)
  
  print(N_all)     # 22407
  print(N_marine)  # 34515

  # How many lake samples have sequencing depth lower than all marine samples?
  print(sum_reads_richness_qc %>% filter(total_reads < N_marine))
  
  # SRS to 34515 (min reads in marine samples) for all samples 
  # This will remove 4 lake samples.
  {
    SRS_all_35k_in <- as.data.frame(t(all_reads_wide))  # SRS requires data.frame which "rows = taxa, columns = samples"
    
    SRS_all_35k_in <- SRS_all_35k_in[, colSums(SRS_all_35k_in) >= N_marine]
    
    SRS_all_35k_out <- SRS(data = SRS_all_35k_in, Cmin = N_marine)
    
    # recover taxa names and sample names
    rownames(SRS_all_35k_out) <- rownames(SRS_all_35k_in)
    
    # to long table
    SRS_all_35k <- as.data.frame(t(SRS_all_35k_out)) %>%  # Convert back to "rows = samples, columns = taxa"
      rownames_to_column("sample_id") %>%
      pivot_longer(cols = -sample_id, names_to = "scientific_name", values_to = "SRS_counts") %>%
      separate(sample_id, into = c("core", "age"), sep = "__") %>%
      mutate(age = as.numeric(age))
    
    rm(SRS_all_35k_in, SRS_all_35k_out)
  }
  
  write_csv(SRS_all_35k, paste0(inputpath, "SRS_reads_all_samples_qc_richness10.csv"))
}