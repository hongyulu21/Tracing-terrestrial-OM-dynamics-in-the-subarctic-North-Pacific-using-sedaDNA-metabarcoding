# ------------------------------------------------------------------------------
# 9 Taxon relative abundance trends correlations
# ------------------------------------------------------------------------------

# This script assumes that all required input files are available locally.
# Input/output directories must be specified by the user.

# Input files:
# 1. Marine QC-filtered reads data (reads_marine_qc_richness10.csv)
# 2. Lake QC-filtered reads data (reads_lake_qc_richness10.csv)
# 3. Taxon contribution to Hill N2 diversity (alpha_div_contri.xlsx)

# ------------------------------------------------------------------------------

rm(list=ls())

library(readxl)
library(openxlsx)
library(tidyverse)
library(compositions)
library(ggrepel)

# ------------------------------------------------------------------------------

### GENERAL SETTINGS ####
{
  # set working directories:
  inputpath  <- "YOUR_INPUT_DIRECTORY/"
  outputpath <- "YOUR_OUTPUT_DIRECTORY/"
  
  marine_core <- c("SO201-2-12KL", "SO202-18-3-6")
  
  lake_core <- c("Salmon Lake_EN22502","E5_E5","Ilirney_16-KP-01-L02-Long3",
                 "Emanda_Co1412","Bilyakh_PG1755","Rauchuagytgyn_EN18218",
                 "Ulu_EN21103","Ilirney_EN18208","Levinson-Lessing_Co1401")
}

### 1 Load QC-filtered reads and calculate percentages ####
{
  # load reads table
  reads_marine_qc <- read.csv(paste0(inputpath, "reads_marine_qc_richness10.csv"))
  reads_lake_qc <- read.csv(paste0(inputpath, "reads_lake_qc_richness10.csv"))
  
  perc_marine <- reads_marine_qc %>%
    select(-best_family, depth) %>%
    group_by(core, age) %>% 
    mutate(percentage = reads / sum(reads) * 100) %>% 
    ungroup() %>%
    select(-reads) %>%
    arrange(core, age, desc(percentage))
  
  perc_lake <- reads_lake_qc %>%
    select(-best_family, depth) %>%
    group_by(core, age) %>% 
    mutate(percentage = reads / sum(reads) * 100) %>% 
    ungroup() %>%
    select(-reads) %>%
    arrange(core, age, desc(percentage))
}

### 2 Load top 30 taxa ####
{
  alpha_div_contri <- read.xlsx(paste0(outputpath, "alpha_div_contri.xlsx"))
  
  # top 30
  top_taxa <- alpha_div_contri %>%
    filter(rank_contri <= 30) %>% pull(scientific_name)
}

### 3 Set time bin ####
{
  bin_width <- 2000

  perc_marine_bin <- perc_marine %>%
    mutate(age = as.numeric(age),
           bin_start = floor(age / bin_width) * bin_width,
           bin = paste0(bin_start, "–", bin_start + bin_width, "yr"))

  perc_lake_bin <- perc_lake %>%
    mutate(age = as.numeric(age),
           bin_start = floor(age / bin_width) * bin_width,
           bin = paste0(bin_start, "–", bin_start + bin_width, "yr"))

  taxa_union <- union(unique(perc_marine_bin$scientific_name),
                      unique(perc_lake_bin$scientific_name))
  
  # long -> wide
  marine_wide <- perc_marine_bin %>%
    mutate(scientific_name = factor(scientific_name, levels = taxa_union)) %>%
    pivot_wider(names_from = scientific_name,
                values_from = percentage,
                values_fill = 0)
  
  lake_wide <- perc_lake_bin %>%
    mutate(scientific_name = factor(scientific_name, levels = taxa_union)) %>%
    pivot_wider(names_from = scientific_name,
                values_from = percentage,
                values_fill = 0)
}

### 4 Sample-level CLR ####
{
  clr_transform <- function(df_wide, pseudocount = 1e-6) {
    meta <- df_wide %>% select(core, age, bin, bin_start)
    X <- df_wide %>% select(-core, -age, -bin, -bin_start) %>% as.matrix()
    
    X <- X / 100  # percentage -> proportion
    X <- X + pseudocount
    
    clrX <- compositions::clr(compositions::acomp(X))
    clr_df <- as.data.frame(clrX)
    bind_cols(meta, clr_df)
  }
  
  marine_clr <- clr_transform(marine_wide, pseudocount = 1e-6)
  lake_clr   <- clr_transform(lake_wide,   pseudocount = 1e-6)
  
  taxa_cols <- c("core", "age", "bin", "bin_start")
  
  # wide -> long
  marine_clr <- marine_clr %>%
    pivot_longer(
      cols = -taxa_cols,
      names_to = "scientific_name",
      values_to = "clr_abundance"
    )
  lake_clr <- lake_clr %>%
    pivot_longer(
      cols = -taxa_cols,
      names_to = "scientific_name",
      values_to = "clr_abundance"
    )

}

### 5 Create time bin and summaries ####
{
  marine_clr_bin_mean <- marine_clr %>%
    group_by(core, bin_start, bin, scientific_name) %>%
    summarise(
      clr_abundance = mean(clr_abundance, na.rm = TRUE),
      n = n(),
      .groups = "drop"
    )
    
  lake_clr_bin_mean <- lake_clr %>%
    group_by(core, bin_start, bin, scientific_name) %>%
    summarise(
      clr_abundance = mean(clr_abundance, na.rm = TRUE),
      n = n(),
      .groups = "drop"
    )
}

### 6 Spearman correlation ####
{
  # use all taxa
  taxa_marine <- unique(marine_clr_bin_mean$scientific_name)
  
  calc_pair_correlation <- function(df, core1, core2){
    
    overlap_age <- intersect(
      df %>%
        filter(core == core1) %>%
        pull(bin_start),
      df %>%
        filter(core == core2) %>%
        pull(bin_start)
    )
    
    # no overlap
    if(length(overlap_age) == 0){
      return(NULL)
    }
    
    print(paste0(core1, " vs ", core2, ": overlap [",
                 min(overlap_age), ", ", max(overlap_age) + bin_width, "]")
    )
    
    print(paste0(length(overlap_age), " overlapping bins"))
    
    # keep overlap only
    sub_df <- df %>%
      filter(
        core %in% c(core1, core2),
        bin_start %in% overlap_age
      )
    
    taxa_list <- unique(sub_df$scientific_name)
    
    result_list <- vector("list", length(taxa_list))
    
    for(i in seq_along(taxa_list)){
      
      taxon <- taxa_list[[i]]
      
      sub_taxa <- sub_df %>%
        filter(scientific_name == taxon)
      
      x <- sub_taxa %>%
        filter(core == core1) %>%
        pull(clr_abundance)
      
      y <- sub_taxa %>%
        filter(core == core2) %>%
        pull(clr_abundance)
      
      # not enough points
      if(length(x) < 2 || length(y) < 2){
        
        result_list[[i]] <- data.frame(
          pair = paste0(core1, " vs ", core2),
          scientific_name = taxon,
          r_spearman = NA_real_,
          p_spearman = NA_real_,
          n_overlap_bin = length(overlap_age)
        )
        
        next
      }
      
      test_s <- cor.test(
        x,
        y,
        method = "spearman"
      )
      
      result_list[[i]] <- data.frame(
        pair = paste0(core1, " vs ", core2),
        scientific_name = taxon,
        r_spearman = unname(test_s$estimate),
        p_spearman = test_s$p.value,
        n_overlap_bin = length(overlap_age)
      )
      
    }
    
    bind_rows(result_list)
    
  }
  
  # SO201-2-12KL vs SO202-18-3-6
  taxa_correlation_m <- calc_pair_correlation(
    marine_clr_bin_mean,
    "SO201-2-12KL",
    "SO202-18-3-6"
  )
  
  # SO201-2-12KL vs lakes
  taxa_correlation_m1_t <- bind_rows(
    lapply(lake_core, function(lk){
      sub_df <- bind_rows(
        marine_clr_bin_mean %>%
          filter(core == "SO201-2-12KL"),
        lake_clr_bin_mean %>%
          filter(core == lk)
      )
      calc_pair_correlation(
        sub_df,
        "SO201-2-12KL",
        lk
      )
    })
  )
  
  # SO202-18-3-6 vs lakes
  taxa_correlation_m2_t <- bind_rows(
    lapply(lake_core, function(lk){
      sub_df <- bind_rows(
        marine_clr_bin_mean %>%
          filter(core == "SO202-18-3-6"),
        lake_clr_bin_mean %>%
          filter(core == lk)
      )
      calc_pair_correlation(
        sub_df,
        "SO202-18-3-6",
        lk
      )
    })
  )
  
  taxa_correlation <- bind_rows(
    taxa_correlation_m,
    taxa_correlation_m1_t,
    taxa_correlation_m2_t
  ) %>%
    filter(!is.na(r_spearman))
}

### 7 Plot ####
{
  # plot1: correlation summarize each comparison
  {
    # prepare plot data frame
    {
      taxa_correlation_m <- taxa_correlation_m %>%
        filter(scientific_name %in% top_taxa) %>%
        select(scientific_name, r_spearman, pair)
      
      taxa_correlation_m1_t_sum <- taxa_correlation_m1_t %>%
        filter(scientific_name %in% top_taxa) %>%
        group_by(scientific_name) %>%
        summarise(r_spearman = median(r_spearman, na.rm = TRUE),
                  .groups = "drop") %>%
        mutate(pair = "SO201-2-12KL vs lake sum")
      
      taxa_correlation_m2_t_sum <- taxa_correlation_m2_t %>%
        filter(scientific_name %in% top_taxa) %>%
        group_by(scientific_name) %>%
        summarise(r_spearman = median(r_spearman, na.rm = TRUE),
                  .groups = "drop") %>%
        mutate(pair = "SO202-18-3-6 vs lake sum")
      
      df_plot <- bind_rows(
        taxa_correlation_m,
        taxa_correlation_m1_t_sum,
        taxa_correlation_m2_t_sum
      ) %>% 
        filter(!is.na(r_spearman))
    }
   
    # plot
    {
      set.seed(44)
      
      # keep pair order stable
      df_plot$pair <- factor(df_plot$pair, levels = unique(df_plot$pair))
      
      pair_levels <- levels(df_plot$pair)
      
      # 1. build quasirandom positions
      
      p_bee <- ggplot(df_plot, aes(pair, r_spearman)) +
        geom_quasirandom(width = 0.35)
      
      # extract computed positions
      gb <- ggplot_build(p_bee)
      bee_pos <- gb$data[[1]]
      
      # attach final x/y positions
      df_plot <- df_plot %>%
        mutate(x_final = bee_pos$x,
               y_final = bee_pos$y)
      
      # 2. Shift boxplots slightly right
      
      df_plot <- df_plot %>%
        mutate(x_box = c(1.5, 2.5, 3.5)[match(pair, pair_levels)])
      
      # 3. Final plot
      
      p1 <- ggplot() +
        # shifted boxplots
        geom_boxplot(data = df_plot,
                     aes(x = x_box, y = r_spearman, group = pair),
                     width = 0.1, fill = "lightblue", alpha = 0.4, color = "black",
                     linewidth = 0.5, outlier.shape = NA) +
        # beeswarm points
        geom_point(data = df_plot,
                   aes(x = x_final, y = y_final, color = scientific_name),
                   size = 1, alpha = 0.7) +
        # labels attached to true beeswarm positions
        geom_text_repel(data = df_plot,
                        aes(x = x_final, y = y_final, label = scientific_name, color = scientific_name),
                        size = 2,
                        max.overlaps = Inf,
                        force = 0.7, force_pull = 0.3,
                        box.padding = 0.12, point.padding = 0.06,
                        segment.color = "grey75", segment.size = 0.25,
                        min.segment.length = 0,
                        show.legend = FALSE) +
        scale_x_continuous(breaks = c(1, 2, 3), labels = pair_levels) +
        coord_cartesian(ylim = c(-1, 1), clip = "off") +
        labs(x = NULL, y = "Spearman's r") +
        theme_classic() +
        theme(
          # reduce x-axis emphasis
          axis.line.x = element_blank(),
          axis.ticks.x = element_blank(),
          axis.text.x = element_text(size = 11, color = "black"),
          axis.text.y = element_text(size = 11),
          axis.title.y = element_text(size = 14),
          legend.position = "none",
          # space for labels
          plot.margin = margin(t = 15, r = 40, b = 10, l = 40)
        )
    }
    
    ggsave(paste0(outputpath, "spearman_correlation_summarize_each_comparison.pdf"), 
           p1, 
           width = 10, height = 5, dpi = 300)
  }
  
  
  # plot2: correlation summarize each taxon
  {
    # prepare plot data frame
    {
      df_plot2 <- bind_rows(taxa_correlation_m1_t,
                            taxa_correlation_m2_t) %>%
        filter(scientific_name %in% top_taxa) %>%
        filter(!is.na(r_spearman)) %>%
        separate(pair,
                 into = c("marine_core", "lake_core"),
                 sep = " vs ",
                 remove = FALSE)
    }
    
    # plot
    {
      taxa_order <- bind_rows(taxa_correlation_m1_t_sum,
                              taxa_correlation_m2_t_sum) %>%
        group_by(scientific_name) %>%
        summarise(mean_r = mean(r_spearman, na.rm = TRUE), .groups = "drop") %>%
        arrange(mean_r) %>%
        pull(scientific_name)
      
      df_plot2$scientific_name <- factor(df_plot2$scientific_name,
                                         levels = taxa_order)
      
      p2 <- ggplot(df_plot2, aes(x = scientific_name, y = r_spearman)) +
        geom_boxplot(outlier.alpha = 0.4) +
        coord_flip() +
        facet_grid(. ~ marine_core, scales = "free_y") +
        labs(x = "", y = "Spearman‘s r") +
        theme_bw()
      
    }
    
    ggsave(paste0(outputpath, "spearman_correlation_sammarize_each_taxon.pdf"), 
           p2, 
           width = 10, height = 8, dpi = 300)
  }
}