# ------------------------------------------------------------------------------
# 4 α-diversity for marine samples
# ------------------------------------------------------------------------------

# This script assumes that all required input files are available locally.
# Input/output directories must be specified by the user.

# Input files:
# 1. SRS reads data (SRS_reads_all_samples_qc_richness10.csv)

# ------------------------------------------------------------------------------

rm(list=ls())

library(tidyverse)
library(openxlsx)
library(tibble)
library(vegan)
library(hillR)
library(tidyr)
library(ggplot2)
library(mgcv)
library(ggbreak)

### GENERAL SETTINGS ####
{
  # set working directories:
  inputpath  <- "YOUR_INPUT_DIRECTORY/"
  outputpath <- "YOUR_OUTPUT_DIRECTORY/"
  
  marine_core <- c("SO201-2-12KL", "SO202-18-3-6")
}

### 1 Load data ####
SRS_all_35k <- read.csv(paste0(inputpath, "SRS_reads_all_samples_qc_richness10.csv"))

### 2 Sample-level α-diversity ####
{
  # Hill α-diversity based on **SRS@34515 DATA**
  {
    SRS_all_35k_mat <- SRS_all_35k %>%
      mutate(sample_id = paste(core, age, sep = "__")) %>%
      select(-core, -age) %>%
      pivot_wider(names_from = scientific_name, 
                  values_from = SRS_counts, 
                  values_fill = 0) %>%
      column_to_rownames(var = "sample_id") %>%
      as.matrix()
    
    # N0, N1, N2
    N0 <- hill_taxa(SRS_all_35k_mat, q = 0)
    N1 <- hill_taxa(SRS_all_35k_mat, q = 1)
    N2 <- hill_taxa(SRS_all_35k_mat, q = 2)
    
    all_hill_35k <- data.frame(sample_id = rownames(SRS_all_35k_mat),
                               N0 = N0, N1 = N1, N2 = N2 ) %>%
      separate(sample_id, into = c("core", "age"), sep = "__") %>%
      mutate(age = as.numeric(age))
    
    # select marine samples and convert to long format
    marine_hill_35k_long <- all_hill_35k %>%
      filter(core %in% marine_core) %>%
      mutate(sample_id = rownames(.)) %>%
      pivot_longer(cols = c(N0, N1, N2), names_to = "Index", values_to = "Value")
  }
  
  # GAM fit and correlated
  {
    pred_list <- list()
    r_list <- list()
    
    # set k
    k <- 15
    print(paste0("k = ", k))
    
    for (idx in unique(marine_hill_35k_long$Index)) {
      
      print(idx)

      df_sub <- marine_hill_35k_long %>% filter(Index == idx)
      
      df1 <- df_sub %>% filter(core == marine_core[[1]])
      df2 <- df_sub %>% filter(core == marine_core[[2]])
      
      # GAM
      gam1 <- gam(Value ~ s(age, k = k), data = df1, method = "REML")
      gam2 <- gam(Value ~ s(age, k = k), data = df2, method = "REML")
      
      print(marine_core[[1]])
      print(summary(gam1)$s.table)
      print(marine_core[[2]])
      print(summary(gam2)$s.table)
      
      # GAM curves for plot
      age_seq1 <- seq(min(df1$age), max(df1$age), length.out = 200)
      age_seq2 <- seq(min(df2$age), max(df2$age), length.out = 200)
      
      pred1 <- data.frame(
        age = age_seq1,
        Value = predict(gam1, newdata = data.frame(age = age_seq1)),
        core = marine_core[[1]],
        Index = idx
      )
      
      pred2 <- data.frame(
        age = age_seq2,
        Value = predict(gam2, newdata = data.frame(age = age_seq2)),
        core = marine_core[[2]],
        Index = idx
      )
      
      pred_list[[idx]] <- bind_rows(pred1, pred2)
      
      # correlation
      t_min <- max(min(df1$age), min(df2$age))
      t_max <- min(max(df1$age), max(df2$age))
      
      intervals_core1 <- diff(sort(df1$age))
      intervals_core2 <- diff(sort(df2$age))
      
      print(paste0("mean sample intervals of core ",
                   marine_core[[1]], " = ", 
                   round(mean(intervals_core1))))
      print(paste0("mean sample intervals of core ",
                   marine_core[[2]], " = ", 
                   round(mean(intervals_core2))))

      common_time <- seq(t_min, t_max, by = 800)
      
      pred1_c <- predict(gam1, newdata = data.frame(age = common_time))
      pred2_c <- predict(gam2, newdata = data.frame(age = common_time))
      
      test_result <- cor.test(pred1_c, pred2_c, method = "spearman", exact = FALSE)
      r_val <- test_result$estimate
      p_val <- test_result$p.value
      
      r_list[[idx]] <- data.frame(
        Index = idx,
        r = round(r_val,2),
        p = round(p_val,3)
      )
    }
    
    pred_df <- bind_rows(pred_list)
    r_df <- bind_rows(r_list) %>%
      mutate(label = paste0("r = ", r)) %>%
      left_join(
        marine_hill_35k_long %>%
          group_by(Index) %>%
          summarise(
            age = max(age) * 0.8,
            Value = max(Value) * 0.95
          ),
        by = "Index"
      )
    
  }
  
  # Plot α-diversity
  {
    p_hill <- ggplot(marine_hill_35k_long, aes(x = age, y = Value, color = core, group = core)) +
      geom_line(linewidth = 0.5, alpha = 0.5) +
      geom_point(size = 1.5, alpha = 0.5) +
      geom_line(data = pred_df,
                aes(x = age, y = Value, color = core),
                linewidth = 1, alpha = 1) +
      geom_text(data = r_df,
                aes(x = age, y = Value, label = label),
                inherit.aes = FALSE,
                hjust = 0) +
      facet_wrap(~Index, ncol = 1, scales = "free_y") +
      theme_bw() +
      labs(x = "Age", y = "Index Value", color = "Core")
    
    p_hill
    
    ggsave(paste0(outputpath, "alpha div.pdf"),
           p_hill, 
           width = 7, height = 5, dpi = 300)
  }
}

### 3 species contribution to alpha diversity ####
{
  scientific_names <- SRS_all_35k %>%
    filter(core %in% marine_core) %>%
    filter(SRS_counts > 0) %>%
    select(scientific_name) %>%
    distinct() %>%
    pull(scientific_name)
  
  all_alpha_div_minus_x <- tibble()
  
  for (x in scientific_names) {
    
    print(paste0("remove: ", x))
    
    reads_minus_x <- SRS_all_35k %>% 
      filter(core %in% marine_core) %>%
      mutate(sample_id = paste(core, age, sep = "__")) %>%
      select(-core, -age) %>%
      filter(scientific_name != x)
    
    reads_munus_x_mat <- reads_minus_x %>%
      pivot_wider(names_from = scientific_name, values_from = SRS_counts, values_fill = 0) %>%
      column_to_rownames("sample_id") %>%
      as.matrix()
    
    N2_minus_x <- hill_taxa(reads_munus_x_mat, q=2)
    
    alpha_div_minus_x <- data.frame(
      sample_id = rownames(reads_munus_x_mat),
      scientific_name = x,
      N2_minus_x = N2_minus_x
    )
      
    rownames(alpha_div_minus_x) <- NULL
      
    all_alpha_div_minus_x <- rbind(all_alpha_div_minus_x, alpha_div_minus_x)
  }
  
  alpha_div_contri <- full_join(all_alpha_div_minus_x, 
                                marine_hill_35k_long %>% filter(Index == "N2"), 
                                by = "sample_id") %>%
    mutate(N2_delta = Value - N2_minus_x) %>%
    group_by(scientific_name) %>%
    summarise(N2_delta = mean(N2_delta)) %>%
    mutate(contribution = abs(N2_delta)/sum(abs(N2_delta))) %>%
    mutate(rank_contri = rank(-contribution, ties.method = "min")) %>%
    arrange(desc(contribution)) %>%
    mutate(scientific_name = reorder(scientific_name, -contribution))
  
  top_30 <- alpha_div_contri %>% filter(rank_contri <= 30)
  
  print(top_30, n=30)
  
  p_N2_delta <- ggplot(top_30, aes(x = scientific_name, y = N2_delta, fill = N2_delta > 0)) +
    geom_col() +
    scale_y_break(c(-2.1, -0.1)) +
    geom_hline(yintercept = 0, linetype = "dashed") +
    scale_fill_discrete(name = "Effect on Hill N2",
                        labels = c("Decreases N2 (removal increases N2)", "Increases N2 (removal decreases N2)")) +
    labs(x = NULL,
         y = "Jackknife effect on Hill N2 (Delta N2)") +
    theme_bw() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  
  ggsave(paste0(outputpath, "N2 jackknife top 30.pdf"), p_N2_delta, width = 8, height = 4)
  
  write.xlsx(alpha_div_contri, paste0(outputpath, "alpha_div_contri.xlsx"))
}
