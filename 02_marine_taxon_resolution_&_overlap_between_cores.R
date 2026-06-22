# ------------------------------------------------------------------------------
# 2 Taxonomic resolution overview of marine cores
# ------------------------------------------------------------------------------

# This script assumes that all required input files are available locally.
# Input/output directories must be specified by the user.

# Input files:
# 1. Marine QC-filtered reads data (reads_marine_qc_richness10.csv)

# ------------------------------------------------------------------------------

rm(list=ls())

library(tidyverse)
library(crayon)

### GENERAL SETTINGS ####
{
  # set working directories:
  inputpath  <- "YOUR_INPUT_DIRECTORY/"
  outputpath <- "YOUR_OUTPUT_DIRECTORY/"
  
  marine_core <- c("SO201-2-12KL", "SO202-18-3-6")
}

### 1 Load data with quality control ####
reads_marine <- read_csv(paste0(inputpath, "/reads_marine_qc_richness10.csv"))

### 2 Taxonomic resolution ####
{
  core_taxa <- reads_marine %>%
    filter(reads > 0) %>%
    mutate(scientific_name = str_trim(scientific_name),
           best_family = str_trim(best_family)) %>%
    distinct(core, scientific_name, best_family)
  
  taxa_ad_level <- core_taxa %>%
    mutate(level = case_when(
      str_detect(scientific_name, "\\bsubg\\.\\s") ~ "subgenus-level",
      str_detect(scientific_name, "\\bsect\\.\\s") ~ "section-level",
      str_detect(scientific_name, "\\bser\\.\\s")  ~ "series-level",
      str_detect(scientific_name, "\\bsubsp\\.\\s") ~ "subspecies-level",
      str_detect(scientific_name, "\\bvar\\.\\s")   ~ "variety-level",
      str_detect(scientific_name, "\\bf\\.\\s")     ~ "forma-level",
      str_detect(scientific_name, "\\s") ~ "species-level",
      !is.na(best_family) & scientific_name == best_family ~ "family-level",
      str_ends(scientific_name, "oideae") ~ "subfamily-level",
      str_ends(scientific_name, "inae")   ~ "subtribe-level",
      str_ends(scientific_name, "eae")    ~ "tribe-level",
      TRUE ~ "genus-level"
    )) %>%
    select(scientific_name, best_family, level) %>% distinct()
  
  tax_level <- unique(taxa_ad_level$level)
  
  for(i in tax_level) {
    cat("\n",green(paste0(i, " = ", nrow(taxa_ad_level %>% filter(level ==i)))))
  }
}

### 3 Taxon overlap in 2 cores ####
{
  taxa_by_core <- core_taxa %>%
    mutate(level = case_when(
      str_detect(scientific_name, "\\bsubg\\.\\s") ~ "intermediate",
      str_detect(scientific_name, "\\bsect\\.\\s") ~ "intermediate",
      str_detect(scientific_name, "\\bser\\.\\s")  ~ "intermediate",
      str_detect(scientific_name, "\\bsubsp\\.\\s") ~ "species-level",
      str_detect(scientific_name, "\\bvar\\.\\s")   ~ "species-level",
      str_detect(scientific_name, "\\bf\\.\\s")     ~ "species-level",
      str_detect(scientific_name, "\\s") ~ "species-level",
      !is.na(best_family) & scientific_name == best_family ~ "family-level",
      str_ends(scientific_name, "oideae") ~ "intermediate",
      str_ends(scientific_name, "inae")   ~ "intermediate",
      str_ends(scientific_name, "eae")    ~ "intermediate",
      TRUE ~ "intermediate"
    )) %>%
    group_by(scientific_name) %>%
    mutate(overlap = ifelse(n_distinct(core) > 1, "shared", "core-specific")) %>%
    ungroup()
  
  cat("\n",green(paste0("shared = ", nrow(taxa_by_core %>% filter(overlap == "shared", core == marine_core[[1]])))),
      "\n",green(paste0(marine_core[[1]], " specific = ", nrow(taxa_by_core %>% filter(overlap == "core-specific", core == marine_core[[1]])))),
      "\n",green(paste0(marine_core[[1]], " specific = ", nrow(taxa_by_core %>% filter(overlap == "core-specific", core == marine_core[[2]])))))
  
  plot_df <- taxa_by_core %>%
    count(core, overlap, level, name = "n_taxa") %>%
    mutate(
      overlap = factor(overlap, levels = c("shared", "core-specific")),
      level   = factor(level, levels = c("species-level", "intermediate", "family-level"))
    )
  
  level_order <- c("family-level", "intermediate", "species-level")
  part_order  <- c("shared", "core-specific")
  
  plot_df2 <- plot_df %>%
    mutate(
      level = factor(level, levels = level_order),
      overlap  = factor(overlap,  levels = part_order),
      stack_id = factor(
        paste(level, overlap, sep = "__"),
        levels = as.vector(outer(level_order, part_order, paste, sep="__"))
      )
    ) %>%
    arrange(core, stack_id)
  
  p_taxa <- ggplot(plot_df2,
                   aes(x = core, y = n_taxa,
                       fill = level,
                       alpha = overlap,
                       group = stack_id)) +
    geom_col(position = position_stack(reverse = TRUE), width = 0.7) +
    scale_alpha_manual(values = c("shared" = 1, "core-specific" = 0.4),
                       name = "Occurrence") +
    labs(x = NULL, y = "Number of taxa (entire record)", fill = "Taxonomic level") +
    theme_classic()
  
  ggsave(paste0(outputpath, "taxa overview.pdf"), p_taxa, width = 4, height = 5)
}

### 4 Family-level distribution of detected taxa
{
  family_plot <- core_taxa %>%
    filter(!is.na(best_family)) %>%
    count(best_family, name = "n_taxa") %>%
    arrange(desc(n_taxa)) %>%
    mutate(best_family = ifelse(n_taxa == 1, "Others", best_family)) %>%
    group_by(best_family) %>%
    summarise(n_taxa = sum(n_taxa), .groups = "drop") %>%
    arrange(desc(n_taxa)) %>%
    mutate(
      best_family = factor(
        best_family,
        levels = c(setdiff(best_family, "Others"), "Others")
      )
    )
 
  p_family <- ggplot(family_plot,
                     aes(x = best_family,
                         y = n_taxa)) +
    geom_col() +
    labs(
      x = "Family",
      y = "Number of taxa (union of both cores)"
    ) +
    scale_y_continuous(
      breaks = function(x) seq(0, ceiling(max(x) / 2) * 2, by = 2),
      labels = function(x) ifelse(x %% 10 == 0, x, "")
    ) +
    theme_classic() +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1)
    )
   
  ggsave(paste0(outputpath, "family overview.pdf"), p_family, width = 32, height = 4)
}