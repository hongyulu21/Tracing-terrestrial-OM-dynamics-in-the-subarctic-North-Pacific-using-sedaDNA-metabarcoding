# ------------------------------------------------------------------------------
# 10 Indicator taxa analysis
# ------------------------------------------------------------------------------

# This script assumes that all required input files are available locally.
# Input/output directories must be specified by the user.

# Input files:
# 1. fasta file of the SibAla_2023 database
# 2. GBIF occurrence data - GBIF.org (14 August 2025) GBIF Occurrence Download.
#    DOI: https://doi.org/10.15468/dl.wjrknm
# 3. Marine sedaDNA data (marine_data/...file01...xlsx)
# 4. Lake sedaDNA data (lake_data/combined...csv)

# This workflow includes a manual taxonomic validation step for ambiguous
# GBIF matches. The file "manual_check_gbif_id.xlsx" contains the validated
# assignments and is required to reproduce the final results.

# ------------------------------------------------------------------------------

rm(list = ls())

library(readxl)
library(openxlsx)
library(tidyverse)
library(sf)
library(rnaturalearth)
library(httr)
library(jsonlite)
library(indicspecies)

### GENERAL SETTINGS ###
{
  # set working directories:
  inputpath  <- "YOUR_INPUT_DIRECTORY/"
  outputpath <- "YOUR_OUTPUT_DIRECTORY/"
  temp_path  <- "YOUR_TEMP_DIRECTORY/"
  
  marine_core <- c("SO201-2-12KL", "SO202-18-3-6")
}

### 1 Load regions #####
{
  # Define Mercator projection centered at 180°
  mercator_proj <- "+proj=merc +lon_0=180 +datum=WGS84 +units=m"
  
  sf::sf_use_s2(FALSE)
  sibala_box1 <- st_as_sfc(st_bbox(c(xmin = 50, xmax = 150, ymin = 55, ymax = 90),crs = 4326))
  sibala_box2 <- st_as_sfc(st_bbox(c(xmin = 150, xmax = 165, ymin = 40, ymax = 90), crs = 4326))
  sibala_box3 <- st_as_sfc(st_bbox(c(xmin = 165, xmax = 180, ymin = 58, ymax = 90), crs = 4326))
  sibala_box4 <- st_as_sfc(st_bbox(c(xmin = -180, xmax = -165, ymin = 58, ymax = 90), crs = 4326))
  sibala_box5 <- st_as_sfc(st_bbox(c(xmin = -165, xmax = -140, ymin = 40, ymax = 90), crs = 4326))
  
  sibala_box_e <- st_union(sibala_box1, st_union(sibala_box2, sibala_box3))
  sibala_box_w <- st_union(sibala_box4, sibala_box5)
  
  sibala_clean_sf <- st_union(sibala_box_e, sibala_box_w)
  
  russia <- ne_countries(scale = "medium", returnclass = "sf") %>%
    filter(admin == "Russia")
  us_canada <- ne_countries(scale = "medium", returnclass = "sf") %>%
    filter(admin == "United States of America" | admin == "Canada")
  
  Sib_sf <- st_intersection(russia, sibala_clean_sf)
  Ala_sf <- st_intersection(us_canada, sibala_clean_sf)
  
  # Transform shapefiles to Mercator projection centered at 180°
  Sib_sf_mercator <- st_transform(Sib_sf, crs = mercator_proj)
  Ala_sf_mercator <- st_transform(Ala_sf, crs = mercator_proj)
  
  # text plot
  ggplot() +
    geom_sf(data = Sib_sf_mercator, fill = "lightblue", color = "blue") +
    geom_sf(data = Ala_sf_mercator, fill = "lightgreen", color = "green") +
    theme_minimal()
  
  Sib_sf$region <- "Siberia"
  Ala_sf$region <- "Alaska"
  
  regions_sf <- rbind(Sib_sf, Ala_sf)
  
  rm(sibala_box1, sibala_box2, sibala_box3, sibala_box4, sibala_box5,
     sibala_box_e, sibala_box_w, russia, us_canada)
}

### 2 Load data #####
{
  # 1.1 load reference database
  {
    # read fasta of sibala database
    seq_taxa_sibala_fasta <- Biostrings::readDNAStringSet(paste0(inputpath, "2023-10-17_Sib5510Seq_sequencetable_siberia55_occ10_clean_nodots_withrank_final.fasta"))
    
    seq_char <- as.character(seq_taxa_sibala_fasta)
    headers <- names(seq_taxa_sibala_fasta)
        
    parse_header <- function(h){
      seq_id <- str_split(h, " ", n = 2)[[1]][1]
      annot <- str_split(h, " ", n = 2)[[1]][2]
      fields <- str_split(annot, ";\\s*")[[1]]
      kv <- str_split_fixed(fields, "=", 2)
      vals <- kv[,2]
      names(vals) <- kv[,1]
      vals["seq_id"] <- seq_id
      as.list(vals)
    }

    meta_list <- lapply(headers, parse_header)
    
    # list -> dataframe
    seq_taxa_sibala <- bind_rows(meta_list)
    
    # add seq
    seq_taxa_sibala$DNA_SEQ <- seq_char
    
    # rename
    seq_taxa_sibala <- seq_taxa_sibala %>%
      rename(ncbi_family_id = family,
             ncbi_family = family_name,
             ncbi_genus_id = genus,
             ncbi_genus = genus_name,
             ncbi_species_id = taxid,
             ncbi_species = final_name) %>%
      select(DNA_SEQ, ncbi_species, ncbi_species_id, ncbi_genus, ncbi_genus_id, ncbi_family, ncbi_family_id)
    
    seq_taxa_sibala$DNA_SEQ <- tolower(seq_taxa_sibala$DNA_SEQ)
    
    rm(headers, seq_char, meta_list, seq_taxa_sibala_fasta)
  }
  
  # 1.2 load GBIF occurrence data
  {
    # read occurrence table:
    gbif_sibala <- read.table(paste0(inputpath, "0006480-250811113504898.csv"), 
                              sep="\t", header=TRUE, comment.char="#", na.strings=".", stringsAsFactors=FALSE, quote="", fill=TRUE)
    
    # gbif clean
    gbif_sibala <- gbif_sibala %>%
      filter(!is.na(decimalLongitude) & !is.na(decimalLatitude))
    
    # filter taxa in the dataframe for Streptophyta:
    gbif_sibala <- subset(gbif_sibala, phylum == "Tracheophyta" | phylum == "Bryophyta" | 
                                       phylum == "Marchantiophyta" | phylum == "Anthocerotophyta")
    
    # filter occurrences >= 10
    gbif_sibala <- gbif_sibala %>%
      group_by(species) %>%
      mutate(occ = length(species)) %>%
      ungroup() %>%
      filter(occ >= 10)
  }
  
  # 1.3 Load marine core data
  {
    seq_obi_assignment <- data.frame(DNA_SEQ = character(), scientific_name = character())

    for(i in 1:length(marine_core)){
      
      # load seq data
      dat_file <- list.files(path = paste0(inputpath, "marine_data/"), pattern = marine_core[[i]])
      dat <- read_xlsx(paste0(inputpath, "marine_data/", dat_file), sheet="Sheet 1", col_names=TRUE, trim_ws=TRUE) %>% rename(DNA_SEQ = NUC_SEQ)
      
      rm(dat_file)
      
      # -------------------------------------------------------------------------------------------------
      
      # extract sequence, family, samples and blanks:
      sampleid <- names(select(dat, contains("sample:")))
      cols_need <- c("DNA_SEQ", "scientific_name", "best_family", sampleid) 
      id1_need  <- dat[, cols_need] 
      
      rm(sampleid, dat, cols_need)
      
      # -------------------------------------------------------------------------------------------------
      
      # remove blanks:
      id1_samples <- id1_need[, !(grepl("blank", colnames(id1_need)))]
      
      # replace any NA with 0:
      id1_count <- id1_samples[-c(1:which(names(id1_samples) == "best_family"))]
      id1_count[is.na(id1_count)] <- 0
      
      # -------------------------------------------------------------------------------------------------
      
      # extract the Extraction_number and set them as column names:
      colna_extract <- unlist(lapply(strsplit(split="_", names(id1_count)),function(x)return(x[4])))  # the extraction number is the forth element after splitting up the sample name
      colnames(id1_count) <- colna_extract
      
      rm(colna_extract)
      
      # make the column names unique (for identifying replicates):
      colnames(id1_count) <- make.unique(as.character(names(id1_count)), sep = "_")
      names(id1_count)
      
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
      
      # -------------------------------------------------------------------------------------------------
      
      seq_obi_assignment <- rbind(seq_obi_assignment, 
                                  final %>% select(DNA_SEQ, scientific_name, best_family)) %>% distinct()
      
      rm(final)
    }
    
    seq_obi_assignment <- seq_obi_assignment %>% rename(obi_assignment = scientific_name)
  }
  
  # 1.4 Load lake core data
  {
    lake_cores_dat <- read_csv(paste0(inputpath, "lake_data/combined_metabarcoding_dataset_sequences_orig_ages_longformat.csv"))
    
    seq_sample_count <- lake_cores_dat %>%
      select(core, sample_name, Extraction_number, age, depth) %>%
      group_by(core, age) %>%
      mutate(duplicates = n_distinct(sample_name)) %>%
      filter(duplicates > 1) %>%
      distinct()
    
    seq_sample_count
    
    # there are some samples with a same age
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
    
    lake_cores_final <- lake_cores_unique_age %>%
      select(lake_name, core, NUC_SEQ, scientific_name, best_family, counts, age, depth) %>%
      mutate(core = paste0(lake_name, "_", core)) %>%
      select(-lake_name)
    
    rm(lake_cores_dat, lake_cores_unique_age)
    
    # make percentages from final:
    lake_cores_final_perc_scientific_age <- lake_cores_final %>%
      select(-NUC_SEQ, -best_family) %>%
      group_by(core, age, scientific_name) %>% 
      mutate(counts = sum(counts)) %>% 
      ungroup() %>% 
      distinct() %>% 
      group_by(core, age) %>% 
      mutate(
        total_counts = sum(counts, na.rm = TRUE),
        percentage = (counts / total_counts)*100) %>% 
      ungroup() %>% 
      arrange(age)
    
    lake_cores_final_perc_scientific_age <- lake_cores_final_perc_scientific_age[order(lake_cores_final_perc_scientific_age$age), ]
    
    # find na
    lake_cores_final_perc_scientific_age_na <- lake_cores_final_perc_scientific_age %>%
      filter(is.na(percentage)) %>%
      select(core, age, total_counts) %>%
      distinct()
    
    unique(lake_cores_final_perc_scientific_age_na$core)
    
    # remove na
    lake_cores_final_perc_scientific_age <- lake_cores_final_perc_scientific_age %>%
      filter(!is.na(percentage))
    
    # test if percentage is 100
    test_perc_scientific_age <- lake_cores_final_perc_scientific_age %>% 
      select(-counts) %>% 
      distinct() %>% 
      group_by(core, age) %>%
      mutate(rel_abundt = sum(percentage)) %>% 
      ungroup()
    
    unique(test_perc_scientific_age$rel_abundt)
    
    all_lake_cores_perc_scientific_age <- lake_cores_final_perc_scientific_age %>%
      select(age, scientific_name, percentage, core)
    
    rm(test_perc_scientific_age)
    rm(lake_cores_final_perc_scientific_age_na)
    rm(lake_cores_final)
    rm(lake_cores_final_perc_scientific_age)
  }
} 

### 3 Taxonomic mapping and GBIF identifier assignment #####
# 3.1 Mapping 1: ASV -> species name in database -> GBIF taxonKey
{
  gbif_match <- function(name){
    url <- paste0(
      "https://api.gbif.org/v1/species/match?name=",
      URLencode(name)
    )
    res <- jsonlite::fromJSON(
      httr::content(httr::GET(url), "text", encoding = "UTF-8")
    )
    if (is.null(res$usageKey) || length(res$usageKey) == 0){
      return(data.frame(
        input = name,
        usageKey = NA,
        scientificName = NA,
        genus = NA,
        rank = NA,
        confidence = NA,
        matchType = NA,
        status = NA
      ))
    }
    genus <- NA
    if (!is.null(res$scientificName)) {
      genus <- strsplit(res$scientificName, " ")[[1]][1]
    }
    data.frame(
      input = name,
      usageKey = res$usageKey,
      scientificName = res$scientificName,
      genus = genus,
      rank = res$rank,
      confidence = res$confidence,
      matchType = res$matchType,
      status = res$status
    )
  }
  
  # select only the sequences presented in the cores
  seq_taxa_in_cores <- seq_taxa_sibala[seq_taxa_sibala$DNA_SEQ %in% 
                                         seq_obi_assignment$DNA_SEQ, ] %>% 
    arrange(DNA_SEQ)   # 428 sequences from database are present in cores
  
  taxa_list <- unique(seq_taxa_in_cores$ncbi_species)
  
  gbif_map <- do.call(rbind, lapply(taxa_list, gbif_match))
  
  seq_taxa_in_cores_add <- seq_taxa_in_cores %>%
    select(DNA_SEQ, ncbi_species_id, ncbi_species, ncbi_genus) %>%
    left_join(gbif_map, by = c("ncbi_species" = "input")) %>%
    rename(gbif_id_api = usageKey,
           gbif_scientificName = scientificName,
           gbif_genus = genus) 

  check_api_missing <- seq_taxa_in_cores_add %>%
    select(-DNA_SEQ) %>%
    filter(is.na(gbif_id_api)) %>%
    distinct()
  
  check_problematic_id <- seq_taxa_in_cores_add %>%
    select(-DNA_SEQ) %>%
    filter(!is.na(gbif_id_api)) %>%
    distinct() %>%
    mutate(
      need_manual_check = case_when(
        # 1. The API did not resolve species
        matchType != "EXACT" ~ TRUE,
        # 2. Conflict genus
        ncbi_genus != gbif_genus ~ TRUE,
        # 3. Low confidence
        confidence < 95 ~ TRUE,
        TRUE ~ FALSE
      )
    )
  
  manual_check <- check_problematic_id %>%
    filter(need_manual_check == TRUE) %>%
    bind_rows(check_api_missing)
  
  manual_check <- manual_check %>%
    mutate(
      gbif_id_final = NA_integer_,
      scientificName_final = NA_character_,
      species_final = NA_character_,
      decision = NA_character_,
    )
  
  write.xlsx(manual_check, paste0(temp_path, "manual_check_gbif_id.xlsx"))
  
  # ------------------------------------------------------------------
  # Manual validation of problematic GBIF matches:
  # Taxa with ambiguous, low-confidence, conflicting, or missing GBIF matches
  # were reviewed manually. The validated taxonomic assignments are stored in
  # "manual_check_gbif_id.xlsx".
  # ------------------------------------------------------------------
  
  manual_check_final <- read.xlsx(paste0(temp_path, "manual_check_gbif_id.xlsx")) %>%
    mutate(ncbi_species_id = as.character(ncbi_species_id))
  
  seq_taxa_in_cores_checked <- seq_taxa_in_cores_add %>%
    left_join(
      manual_check_final %>%
        select(ncbi_species_id, gbif_id_final, scientificName_final, species_final, decision),
      by = "ncbi_species_id"
    ) %>%
    mutate(
      gbif_id = ifelse(!is.na(gbif_id_final), gbif_id_final, gbif_id_api),
      scientificName = ifelse(!is.na(scientificName_final), scientificName_final, gbif_scientificName),
      species = ifelse(!is.na(species_final), species_final, ncbi_species),
      decision = ifelse(is.na(decision), "ACCEPTED", decision)
    )
  
  seq_taxa_in_cores_checked %>% filter(decision != "ACCEPTED") %>% 
    select(ncbi_species_id, ncbi_species, gbif_id_api, rank, matchType, decision)
  # We cannot find precise taxonomic information for these species.
  
  seq_taxa_in_cores_taxonKey <- seq_taxa_in_cores_checked %>%
    filter(decision == "ACCEPTED") %>%
    select(DNA_SEQ, gbif_id, scientificName) %>%
    rename(taxonKey = gbif_id)
  
}  


# 3.2 Mapping 2: taxonKey to speciesKey
{
  gbif_taxonKey_to_speciesKey <- gbif_sibala %>%
    select(taxonKey, speciesKey, species) %>%
    distinct()
  
  seq_taxa_in_cores_speciesKey <- seq_taxa_in_cores_taxonKey %>%
    left_join(gbif_taxonKey_to_speciesKey, by = "taxonKey") %>%
    filter(!is.na(speciesKey))
}

# add obitools assignment
seq_taxa_in_cores_final <- seq_taxa_in_cores_speciesKey %>%
  left_join(seq_obi_assignment, by = "DNA_SEQ")

rm(check_api_missing, 
   check_problematic_id, 
   manual_check, 
   manual_check_final, 
   seq_taxa_in_cores,
   seq_taxa_in_cores_add,
   seq_taxa_in_cores_checked,
   seq_taxa_in_cores_taxonKey,
   seq_taxa_in_cores_speciesKey)

### 4 Statistics of gbif occ ################################
{
  # Count the gbif occurrences of the current sequences in each watershed
  
  # Convert points to an sf object in WGS84 (EPSG:4326)
  gbif_occ_sf <- st_as_sf(gbif_sibala, coords = c("decimalLongitude", "decimalLatitude"), crs = 4326)
  
  occ_region <- st_join(gbif_occ_sf, regions_sf)
  
  species_region <- occ_region %>%
    st_drop_geometry() %>%
    group_by(speciesKey, region) %>%
    summarise(n = n(), .groups = "drop")
  
  seq_taxa_region <- seq_taxa_in_cores_final %>%
    left_join(species_region, by = "speciesKey") %>%
    filter(!is.na(region))
  
  mat <- seq_taxa_region %>%
    mutate(presence = 1) %>%
    select(obi_assignment, region, presence) %>%
    distinct() %>%
    pivot_wider(
      names_from = region,
      values_from = presence,
      values_fill = 0
    )
  
  indicators_gbif <- mat %>%
    filter(
      (Siberia == 1 & Alaska == 0) |
        (Siberia == 0 & Alaska == 1)
    ) %>%
    mutate(modern_region = case_when(
      Siberia == 1 ~ "Siberia",
      Alaska == 1 ~ "Alaska"
    )) %>%
    left_join(seq_obi_assignment, by = "obi_assignment") %>% 
    mutate(bp = nchar(DNA_SEQ)) %>%
    select(obi_assignment, best_family, bp, modern_region)
  
  write.xlsx(indicators_gbif, paste0(outputpath, "indicator taxa sib&ala gbif.xlsx"))
}

### 4 Check presence of candidate indicators in lake records

# 4.1 IndVal
{
  all_lake_cores_perc_scientific_sum <- all_lake_cores_perc_scientific_age %>%
    mutate(presence = ifelse(percentage > 0, 1, 0)) %>%
    group_by(core, scientific_name) %>%
    summarise(
      mean_percentage = mean(percentage, na.rm = TRUE),
      presence = ifelse(sum(presence) > 0, 1, 0),
      .groups = "drop"
    )
  
  percentage_matrix_lake <- all_lake_cores_perc_scientific_sum %>%
    select(core, scientific_name, mean_percentage) %>%
    pivot_wider(names_from = scientific_name, values_from = mean_percentage, values_fill = 0)
  
  percentage_matrix_lake <- percentage_matrix_lake %>%
    column_to_rownames("core") %>%
    as.data.frame()
  
  unique(rownames(percentage_matrix_lake))
  
  # set group of lakes
  group_lake <- rep(NA, nrow(percentage_matrix_lake))
  names(group_lake) <- rownames(percentage_matrix_lake)
  
  # assign each site to a group
  group_lake[c("Bilyakh_PG1755", "Emanda_Co1412",  "Ilirney_16-KP-01-L02-Long3", "Ilirney_EN18208",
               "Levinson-Lessing_Co1401", "Rauchuagytgyn_EN18218", "Ulu_EN21103")] <- "sib_lake"
  
  group_lake[c("E5_E5", "Salmon Lake_EN22502")] <- "ala_lake"   
  
  group_lake <- factor(group_lake)
  
  table(group_lake)
  which(is.na(group_lake))
  
  indval_lake <- multipatt(percentage_matrix_lake, group_lake, control = how(nperm=999))
  summary(indval_lake)
  
  indval_lake_sign <- as.data.frame(indval_lake$sign)
  indval_lake_sign$scientific_name <- rownames(indval_lake_sign)
  
  indval_lake_str <- as.data.frame(indval_lake$str)
  colnames(indval_lake_str)[1:3] <- c("str.ala_lake", "str.sib_lake", "str.ala_sib_lake")
  indval_lake_str$scientific_name <- rownames(indval_lake_str)
  
  indval_lake_A <- as.data.frame(indval_lake$A)
  colnames(indval_lake_A)[1:3] <- c("A.ala_lake", "A.sib_lake", "A.ala_sib_lake")
  indval_lake_A$scientific_name <- rownames(indval_lake_A)
  
  indval_lake_B <- as.data.frame(indval_lake$B)
  colnames(indval_lake_B)[1:3] <- c("B.ala_lake", "B.sib_lake", "B.ala_sib_lake")
  indval_lake_B$scientific_name <- rownames(indval_lake_B)
  
  indval_lake_df <- indval_lake_sign %>% 
    left_join(indval_lake_A, by = "scientific_name") %>%
    left_join(indval_lake_B, by = "scientific_name") %>%
    left_join(indval_lake_str, by = "scientific_name") %>%
    select(scientific_name, everything())
  
  write.xlsx(indval_lake_df, paste0(outputpath, "indicator taxa sib&ala lake.xlsx"))
  
  rm(indval_lake_sign, indval_lake_str, indval_lake_A, indval_lake_B)
}

indval_lake_df <- read.xlsx(paste0(outputpath, "indicator taxa sib&ala lake.xlsx")) 

# 4.2 Check indicators
{
  indicators_sib_gbif <- indicators_gbif %>% filter(modern_region == "Siberia") %>% pull(obi_assignment)
  indicators_ala_gbif <- indicators_gbif %>% filter(modern_region == "Alaska") %>% pull(obi_assignment)
  
  length(indicators_sib_gbif)    # 33
  length(indicators_ala_gbif)    # 17
  
  indicators_verify <- indicators_gbif %>%
    mutate(
      lake_occurrence = case_when(
        obi_assignment %in% taxa_sib_lakes_only ~ "Siberia only",
        obi_assignment %in% taxa_ala_lakes_only ~ "Alaska only",
        obi_assignment %in% taxa_both_lakes ~ "Both regions",
        TRUE ~ "Not detected"
      )
    )
  
  write.xlsx(indicators_verify, paste0(outputpath, "evaluation of candidate indicator taxa.xlsx"))
}

# Final indicators (see Appendix C)
Sib_indi_taxa <- c("Spiraea salicifolia", "Filipendula camtschatica",
                   "Diplazium sibiricum")
Ala_indi_taxa <- c("Anticlea elegans", "Astragalus nutzotinensis", 
                   "Boykinia richardsonii", "Eriogonum flavum",
                   "Shepherdia canadensis", "Phacelia", "Tsuga")

### 5 marine stratigraphic plot for indicators ####
{
  reads_marine_qc <- read.csv(paste0(inputpath, "/reads_marine_qc_richness10.csv"))
  
  # calculate percentages
  perc_marine <- reads_marine_qc %>%
    group_by(core, age, depth) %>%
    mutate(percentage = reads / sum(reads) * 100) %>%
    ungroup()
  
  # test if sum percentages is 100
  perc_marine %>%
    group_by(core, age, depth) %>%
    summarise(total = sum(percentage)) %>%
    ungroup() %>%
    filter(abs(total - 100) > 0.01)
  
  plot_dat <- perc_marine %>%
    filter(scientific_name %in% c(Sib_indi_taxa, Ala_indi_taxa)) %>%
    mutate(
      group = ifelse(scientific_name %in% Sib_indi_taxa,
                     "Siberia-side",
                     "Alaska-side"),
      scientific_name = factor(
        scientific_name,
        levels = c(
          # Siberia-side
          "Diplazium sibiricum", "Filipendula camtschatica", "Spiraea salicifolia",
          # Alaska-side
          "Anticlea elegans", "Astragalus nutzotinensis", "Boykinia richardsonii", 
          "Eriogonum flavum", "Shepherdia canadensis", "Phacelia", "Tsuga"
        )
      )
    ) %>%
    mutate(growth_form = case_when(
      scientific_name %in% c("Tsuga") ~ "Tree",
      scientific_name %in% c("Spiraea salicifolia", "Shepherdia canadensis") ~ "Shrub",
      TRUE ~ "Herb"))
  
  p <- ggplot(plot_dat,
              aes(x = percentage, y = age)) +
    
    geom_bar(stat = "identity",
             orientation = "y",
             width = 300,
             aes(fill = group)) +
    
    annotate("segment", x = 0, xend = 0, y = 0, yend = 25000,
             color = "black", linewidth = 0.2) +
    
    facet_grid(~core + scientific_name,
               scales = "free_x") +
    
    scale_y_reverse(
      breaks = seq(0, 25000, by = 5000),
      labels = seq(0, 25, 5),
      limits = c(25000, 0),
      expand = c(0, 0)
    ) +
    
    labs(x = "Relative abundance (%)",
         y = "Age (ka)") +
    
    theme_classic() +
    
    theme(
      strip.background = element_blank(),
      strip.text.x = element_text(
        angle = 90,
        hjust = 0,
        vjust = 1,
        face = "italic"
      )
    )
  
  ggsave(p, file=paste0(outputpath, "indicator_stratigraphic_bar_plot.pdf"), width = 30, height = 15, units = "cm")
}