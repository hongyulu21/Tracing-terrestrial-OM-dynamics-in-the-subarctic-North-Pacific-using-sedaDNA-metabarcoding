# ------------------------------------------------------------------------------
# 7 Taxon relative abundance comparisons
# ------------------------------------------------------------------------------

# This script assumes that all required input files are available locally.
# Input/output directories must be specified by the user.

# Input files:
# 1. Marine QC-filtered reads data (reads_marine_qc_richness10.csv)
# 2. Lake QC-filtered reads data (reads_lake_qc_richness10.csv)

# ------------------------------------------------------------------------------


rm(list=ls())

library(dplyr)
library(ggplot2)
library(ggrepel)

### GENERAL SETTINGS ###
{
  # set working directories:
  inputpath  <- "YOUR_INPUT_DIRECTORY/"
  outputpath <- "YOUR_OUTPUT_DIRECTORY/"
  
  marine_core <- c("SO201-2-12KL", "SO202-18-3-6")
}

### 1 Load data and calculate percentages ####
{
  reads_marine_qc <- read.csv(paste0(inputpath, "/reads_marine_qc_richness10.csv"))
  reads_lake_qc <- read.csv(paste0(inputpath, "/reads_lake_qc_richness10.csv"))

  perc_marine <- reads_marine_qc %>%
    group_by(core, age, scientific_name) %>% 
    summarise(reads = sum(reads), .groups = "drop") %>% 
    group_by(core, age) %>% 
    mutate(percentage = reads / sum(reads) * 100) %>% 
    ungroup() %>%
    arrange(core, age, desc(percentage))
  
  perc_lake <- reads_lake_qc %>%
    group_by(core, age, scientific_name) %>% 
    summarise(reads = sum(reads), .groups = "drop") %>% 
    group_by(core, age) %>% 
    mutate(percentage = reads / sum(reads) * 100) %>% 
    ungroup() %>%
    arrange(core, age, desc(percentage))
}

### 2 Check overlapping ages ####
{
  time_ranges <- rbind(reads_marine_qc, reads_lake_qc) %>%
    group_by(core) %>%
    summarise(
      min_age = min(age, na.rm = TRUE),
      max_age = max(age, na.rm = TRUE),
      n_points = n()
    )
  
  print(time_ranges)
  
  ggplot(time_ranges, aes(y = core)) +
    geom_segment(aes(x = min_age, xend = max_age, yend = core), linewidth=3, color = "lightblue") +
    geom_vline(xintercept = 11700, linetype = "dashed", color = "blue") +
    geom_vline(xintercept = 19000, linetype = "dashed", color = "blue") +
    
    geom_vline(xintercept = time_ranges$min_age[time_ranges$core == "SO201-2-12KL"], linetype = "dashed", color = "grey") +
    geom_vline(xintercept = time_ranges$max_age[time_ranges$core == "SO201-2-12KL"], linetype = "dashed", color = "grey") +
    geom_vline(xintercept = time_ranges$min_age[time_ranges$core == "SO202-18-3-6"], linetype = "dashed", color = "grey") +
    geom_vline(xintercept = time_ranges$max_age[time_ranges$core == "SO202-18-3-6"], linetype = "dashed", color = "grey") +
    
    labs(x = "Age", y = "Core", title = "Time coverage of cores") +
    theme_minimal()
}

### 3 abundance comparison ####
{
  lambda <- 0.125   # set power-transformation exponent
  top_n <- 20
  k_lines <- c(0.5, 1, 2) 
  slopes  <- k_lines^lambda
  
  # LGM
  print("LGM: only Bering Sea")
  {
    sum_lake_LGM <- perc_lake %>%
      filter(age >= 19000) %>%
      group_by(core, scientific_name) %>%              # first average: mean percentage in one core
      summarise(mean_perc_core = mean(percentage),
                .groups = "drop") %>% 
      group_by(scientific_name) %>%                    # second average: mean percentage in all cores
      summarise(mean_perc_lakes = mean(mean_perc_core),
                mean_perc_power_lakes = mean_perc_lakes^lambda)

    m2_LGM <- perc_marine %>%
      filter(core == marine_core[[2]]) %>%
      filter(age >= 19000) %>%
      group_by(scientific_name) %>%
      summarise(mean_perc_m2 = mean(percentage),
                mean_perc_power_m2 = mean_perc_m2^lambda)
    
    #--------------------------------------------------------------------------
    
    # Bering Sea (m2) vs lakes
    {
      m2_vs_sum_lake_LGM <- full_join(m2_LGM, sum_lake_LGM, by = "scientific_name")
      m2_vs_sum_lake_LGM[is.na(m2_vs_sum_lake_LGM)] <- 0
      
      m2_vs_sum_lake_LGM_filter <- bind_rows(
        m2_vs_sum_lake_LGM %>% arrange(desc(mean_perc_m2)) %>% slice_head(n = top_n), 
        m2_vs_sum_lake_LGM %>% arrange(desc(mean_perc_lakes)) %>% slice_head(n = top_n)) %>% 
        distinct()
    }
    
    # correlation test
    {
      m2_vs_sum_lake_LGM_cor_test <- cor.test(m2_vs_sum_lake_LGM$mean_perc_m2,
                                              m2_vs_sum_lake_LGM$mean_perc_lakes,
                                              method = "spearman", exact = FALSE)
      
      m2_vs_sum_lake_LGM_r  <- unname(m2_vs_sum_lake_LGM_cor_test$estimate)
      m2_vs_sum_lake_LGM_p <- m2_vs_sum_lake_LGM_cor_test$p.value
      m2_vs_sum_lake_LGM_r_txt <- sprintf("%.3f", m2_vs_sum_lake_LGM_r)
      m2_vs_sum_lake_LGM_p_txt <- ifelse(m2_vs_sum_lake_LGM_p < 0.001, "< 0.001", sprintf("= %.3f", m2_vs_sum_lake_LGM_p))
    }
    
    # plot
    {
      p_LGM_perc <- ggplot() +
        geom_abline(intercept = 0, slope = slopes, linewidth = 0.3,
                    linetype = c(2, 1, 2), color = "darkgray") +
        geom_point(data = m2_vs_sum_lake_LGM, 
                   aes(x = mean_perc_power_m2, y = mean_perc_power_lakes),
                   size = 1.2, color = "lightgray",
                   show.legend = FALSE) +
        geom_point(data = m2_vs_sum_lake_LGM_filter, 
                   aes(x = mean_perc_power_m2, y = mean_perc_power_lakes, color = scientific_name),
                   size = 1.2,
                   show.legend = FALSE) +
        geom_text_repel(data = m2_vs_sum_lake_LGM_filter, 
                        aes(x = mean_perc_power_m2, y = mean_perc_power_lakes, label = scientific_name, color = scientific_name),
                        size = 2, alpha = 1, fontface = "italic",
                        box.padding = 0.1,
                        point.padding = 0.3,
                        max.overlaps = Inf,
                        show.legend = FALSE) +
        scale_x_continuous(limits = c(0, max(max(m2_vs_sum_lake_LGM$mean_perc_power_m2),max(m2_vs_sum_lake_LGM$mean_perc_power_lakes)))) +
        scale_y_continuous(limits = c(0, max(max(m2_vs_sum_lake_LGM$mean_perc_power_m2),max(m2_vs_sum_lake_LGM$mean_perc_power_lakes)))) +
        labs(x = paste0("Power-transformed mean percantage (Bering Sea)"),
             y = paste0("Power-transformed mean percantage (Lakes average)"),
             title = "LGM (19-26 ka) for Bering Sea core") +
        annotate("text",
                 x = Inf, y = -Inf,
                 label = paste0("r = ", m2_vs_sum_lake_LGM_r_txt, ", p ", m2_vs_sum_lake_LGM_p_txt),
                 hjust = 1, vjust = -1,
                 size = 2) +
        theme_minimal() +
        theme(axis.line = element_line(color = "black"),
              axis.ticks = element_line(color = "black"),
              axis.title = element_text(size = 9),
              axis.text = element_text(size = 8),
              plot.title = element_text(size = 10, face = "bold"))
      
      ggsave(paste0(outputpath, "Bering_Sea_vs_sum_lakes_summarised_LGM_perc.pdf"), p_LGM_perc, width = 4, height = 4)
    }
  }
  
  # Deglaciation
  print("Deglaciation")
  {
    sum_lake_Deglaciation <- perc_lake %>%
      filter(age >= 11700 & age <= 19000) %>%
      group_by(core, scientific_name) %>%
      summarise(mean_perc_core = mean(percentage),
                .groups = "drop") %>% 
      group_by(scientific_name) %>%
      summarise(mean_perc_lakes = mean(mean_perc_core),
                mean_perc_power_lakes = mean_perc_lakes^lambda)
    
    m1_Deglaciation <- perc_marine %>%
      filter(core == marine_core[[1]]) %>%
      filter(age >= 11700 & age <= 19000) %>%
      group_by(scientific_name) %>%
      summarise(mean_perc_m1 = mean(percentage),
                mean_perc_power_m1 = mean_perc_m1^lambda)
    
    m2_Deglaciation <- perc_marine %>%
      filter(core == marine_core[[2]]) %>%
      filter(age >= 11700 & age <= 19000) %>%
      group_by(scientific_name) %>%
      summarise(mean_perc_m2 = mean(percentage),
                mean_perc_power_m2 = mean_perc_m2^lambda)
    
    #--------------------------------------------------------------------------
    
    # Off-Kamchatka (m1) vs sum lakes
    {
      m1_vs_sum_lake_Deglaciation <- full_join(m1_Deglaciation, sum_lake_Deglaciation, by = "scientific_name")
      m1_vs_sum_lake_Deglaciation[is.na(m1_vs_sum_lake_Deglaciation)] <- 0
      
      m1_vs_sum_lake_Deglaciation_filter <- bind_rows(
        m1_vs_sum_lake_Deglaciation %>% arrange(desc(mean_perc_m1)) %>% slice_head(n = top_n), 
        m1_vs_sum_lake_Deglaciation %>% arrange(desc(mean_perc_lakes)) %>% slice_head(n = top_n)) %>% 
        distinct()
    }
    
    # correlation test
    {
      m1_vs_sum_lake_Deglaciation_cor_test <- cor.test(m1_vs_sum_lake_Deglaciation$mean_perc_m1,
                                                       m1_vs_sum_lake_Deglaciation$mean_perc_lakes,
                                                       method = "spearman", exact = FALSE)
      
      m1_vs_sum_lake_Deglaciation_r  <- unname(m1_vs_sum_lake_Deglaciation_cor_test$estimate)
      m1_vs_sum_lake_Deglaciation_p <- m1_vs_sum_lake_Deglaciation_cor_test$p.value
      m1_vs_sum_lake_Deglaciation_r_txt <- sprintf("%.3f", m1_vs_sum_lake_Deglaciation_r)
      m1_vs_sum_lake_Deglaciation_p_txt <- ifelse(m1_vs_sum_lake_Deglaciation_p < 0.001, "< 0.001", sprintf("= %.3f", m1_vs_sum_lake_Deglaciation_p))
    }
    
    # plot
    {
      p_Deglaciation_perc <- ggplot() +
        geom_abline(intercept = 0, slope = slopes, linewidth = 0.3,
                    linetype = c(2, 1, 2), color = "darkgray") +
        geom_point(data = m1_vs_sum_lake_Deglaciation, 
                   aes(x = mean_perc_power_m1, y = mean_perc_power_lakes),
                   size = 1.2, color = "lightgray",
                   show.legend = FALSE) +
        geom_point(data = m1_vs_sum_lake_Deglaciation_filter, 
                   aes(x = mean_perc_power_m1, y = mean_perc_power_lakes, color = scientific_name),
                   size = 1.2,
                   show.legend = FALSE) +
        geom_text_repel(data = m1_vs_sum_lake_Deglaciation_filter, 
                        aes(x = mean_perc_power_m1, y = mean_perc_power_lakes, label = scientific_name, color = scientific_name),
                        size = 2, alpha = 1, fontface = "italic",
                        box.padding = 0.1,
                        point.padding = 0.3,
                        max.overlaps = Inf,
                        show.legend = FALSE) +
        scale_x_continuous(limits = c(0, max(max(m1_vs_sum_lake_Deglaciation$mean_perc_power_m1),max(m1_vs_sum_lake_Deglaciation$mean_perc_power_lakes)))) +
        scale_y_continuous(limits = c(0, max(max(m1_vs_sum_lake_Deglaciation$mean_perc_power_m1),max(m1_vs_sum_lake_Deglaciation$mean_perc_power_lakes)))) +
        labs(x = paste0("Power-transformed mean percantage (Off-Kamchatka)"),
             y = paste0("Power-transformed mean percantage (Lakes average)"),
             title = "Deglaciation (11.7-19 ka)") +
        annotate("text",
                 x = Inf, y = -Inf,
                 label = paste0("r = ", m1_vs_sum_lake_Deglaciation_r_txt, ", p ", m1_vs_sum_lake_Deglaciation_p_txt),
                 hjust = 1, vjust = -1,
                 size = 2) +
        theme_minimal() +
        theme(axis.line = element_line(color = "black"),
              axis.ticks = element_line(color = "black"),
              axis.title = element_text(size = 9),
              axis.text = element_text(size = 8),
              plot.title = element_text(size = 10, face = "bold"))
      
      ggsave(paste0(outputpath, "Off-Kamchatka_vs_sum_lakes_summarised_Deglaciation_perc.pdf"), p_Deglaciation_perc, width = 4, height = 4)
    }
    
    #--------------------------------------------------------------------------
    
    # Bering Sea (m2) vs lakes
    {
      m2_vs_sum_lake_Deglaciation <- full_join(m2_Deglaciation, sum_lake_Deglaciation, by = "scientific_name")
      m2_vs_sum_lake_Deglaciation[is.na(m2_vs_sum_lake_Deglaciation)] <- 0
      
      m2_vs_sum_lake_Deglaciation_filter <- bind_rows(
        m2_vs_sum_lake_Deglaciation %>% arrange(desc(mean_perc_m2)) %>% slice_head(n = top_n), 
        m2_vs_sum_lake_Deglaciation %>% arrange(desc(mean_perc_lakes)) %>% slice_head(n = top_n)) %>% 
        distinct()
    }
    
    # correlation test
    {
      m2_vs_sum_lake_Deglaciation_cor_test <- cor.test(m2_vs_sum_lake_Deglaciation$mean_perc_m2,
                                                       m2_vs_sum_lake_Deglaciation$mean_perc_lakes,
                                                       method = "spearman", exact = FALSE)
      
      m2_vs_sum_lake_Deglaciation_r  <- unname(m2_vs_sum_lake_Deglaciation_cor_test$estimate)
      m2_vs_sum_lake_Deglaciation_p <- m2_vs_sum_lake_Deglaciation_cor_test$p.value
      m2_vs_sum_lake_Deglaciation_r_txt <- sprintf("%.3f", m2_vs_sum_lake_Deglaciation_r)
      m2_vs_sum_lake_Deglaciation_p_txt <- ifelse(m2_vs_sum_lake_Deglaciation_p < 0.001, "< 0.001", sprintf("= %.3f", m2_vs_sum_lake_Deglaciation_p))
    }
    
    # plot
    {
      p_Deglaciation_perc <- ggplot() +
        geom_abline(intercept = 0, slope = slopes, linewidth = 0.3,
                    linetype = c(2, 1, 2), color = "darkgray") +
        geom_point(data = m2_vs_sum_lake_Deglaciation, 
                   aes(x = mean_perc_power_m2, y = mean_perc_power_lakes),
                   size = 1.2, color = "lightgray",
                   show.legend = FALSE) +
        geom_point(data = m2_vs_sum_lake_Deglaciation_filter, 
                   aes(x = mean_perc_power_m2, y = mean_perc_power_lakes, color = scientific_name),
                   size = 1.2,
                   show.legend = FALSE) +
        geom_text_repel(data = m2_vs_sum_lake_Deglaciation_filter, 
                        aes(x = mean_perc_power_m2, y = mean_perc_power_lakes, label = scientific_name, color = scientific_name),
                        size = 2, alpha = 1, fontface = "italic",
                        box.padding = 0.1,
                        point.padding = 0.3,
                        max.overlaps = Inf,
                        show.legend = FALSE) +
        scale_x_continuous(limits = c(0, max(max(m2_vs_sum_lake_Deglaciation$mean_perc_power_m2),max(m2_vs_sum_lake_Deglaciation$mean_perc_power_lakes)))) +
        scale_y_continuous(limits = c(0, max(max(m2_vs_sum_lake_Deglaciation$mean_perc_power_m2),max(m2_vs_sum_lake_Deglaciation$mean_perc_power_lakes)))) +
        labs(x = paste0("Power-transformed mean percantage (Bering Sea)"),
             y = paste0("Power-transformed mean percantage (Lakes average)"),
             title = "Deglaciation (11.7-19 ka)") +
        annotate("text",
                 x = Inf, y = -Inf,
                 label = paste0("r = ", m2_vs_sum_lake_Deglaciation_r_txt, ", p ", m2_vs_sum_lake_Deglaciation_p_txt),
                 hjust = 1, vjust = -1,
                 size = 2) +
        theme_minimal() +
        theme(axis.line = element_line(color = "black"),
              axis.ticks = element_line(color = "black"),
              axis.title = element_text(size = 9),
              axis.text = element_text(size = 8),
              plot.title = element_text(size = 10, face = "bold"))
      
      ggsave(paste0(outputpath, "Bering_Sea_vs_sum_lakes_summarised_Deglaciation_perc.pdf"), p_Deglaciation_perc, width = 4, height = 4)
    }
  }
  
  # Early to Mid Holocene
  print("Early to Mid Holocene")
  {
    sum_lake_early_Holocene <- perc_lake %>%
      filter(age >= 6000 & age <= 11700) %>%
      group_by(core, scientific_name) %>%
      summarise(mean_perc_core = mean(percentage),
                .groups = "drop") %>% 
      group_by(scientific_name) %>%
      summarise(mean_perc_lakes = mean(mean_perc_core),
                mean_perc_power_lakes = mean_perc_lakes^lambda)
    
    m1_early_Holocene <- perc_marine %>%
      filter(core == marine_core[[1]]) %>%
      filter(age >= 6000 & age <= 11700) %>%
      group_by(scientific_name) %>%
      summarise(mean_perc_m1 = mean(percentage),
                mean_perc_power_m1 = mean_perc_m1^lambda)

    m2_early_Holocene <- perc_marine %>%
      filter(core == marine_core[[2]]) %>%
      filter(age >= 6000 & age <= 11700) %>%
      group_by(scientific_name) %>%
      summarise(mean_perc_m2 = mean(percentage),
                mean_perc_power_m2 = mean_perc_m2^lambda)

    #--------------------------------------------------------------------------
    
    # Off-Kamchatka (m1) vs sum lakes
    {
      m1_vs_sum_lake_early_Holocene <- full_join(m1_early_Holocene, sum_lake_early_Holocene, by = "scientific_name")
      m1_vs_sum_lake_early_Holocene[is.na(m1_vs_sum_lake_early_Holocene)] <- 0
      
      m1_vs_sum_lake_early_Holocene_filter <- bind_rows(
        m1_vs_sum_lake_early_Holocene %>% arrange(desc(mean_perc_m1)) %>% slice_head(n = top_n), 
        m1_vs_sum_lake_early_Holocene %>% arrange(desc(mean_perc_lakes)) %>% slice_head(n = top_n)) %>% 
        distinct()
    }
    
    # correlation test
    {
      m1_vs_sum_lake_early_Holocene_cor_test <- cor.test(m1_vs_sum_lake_early_Holocene$mean_perc_m1,
                                                         m1_vs_sum_lake_early_Holocene$mean_perc_lakes,
                                                         method = "spearman", exact = FALSE)
      
      m1_vs_sum_lake_early_Holocene_r  <- unname(m1_vs_sum_lake_early_Holocene_cor_test$estimate)
      m1_vs_sum_lake_early_Holocene_p <- m1_vs_sum_lake_early_Holocene_cor_test$p.value
      m1_vs_sum_lake_early_Holocene_r_txt <- sprintf("%.3f", m1_vs_sum_lake_early_Holocene_r)
      m1_vs_sum_lake_early_Holocene_p_txt <- ifelse(m1_vs_sum_lake_early_Holocene_p < 0.001, "< 0.001", sprintf("= %.3f", m1_vs_sum_lake_early_Holocene_p))
    }
    
    # plot
    {
      p_early_Holocene_perc <- ggplot() +
        geom_abline(intercept = 0, slope = slopes, linewidth = 0.3,
                    linetype = c(2, 1, 2), color = "darkgray") +
        geom_point(data = m1_vs_sum_lake_early_Holocene, 
                   aes(x = mean_perc_power_m1, y = mean_perc_power_lakes),
                   size = 1.2, color = "lightgray",
                   show.legend = FALSE) +
        geom_point(data = m1_vs_sum_lake_early_Holocene_filter, 
                   aes(x = mean_perc_power_m1, y = mean_perc_power_lakes, color = scientific_name),
                   size = 1.2,
                   show.legend = FALSE) +
        geom_text_repel(data = m1_vs_sum_lake_early_Holocene_filter, 
                        aes(x = mean_perc_power_m1, y = mean_perc_power_lakes, label = scientific_name, color = scientific_name),
                        size = 2, alpha = 1, fontface = "italic",
                        box.padding = 0.1,
                        point.padding = 0.3,
                        max.overlaps = Inf,
                        show.legend = FALSE) +
        scale_x_continuous(limits = c(0, max(max(m1_vs_sum_lake_early_Holocene$mean_perc_power_m1),max(m1_vs_sum_lake_early_Holocene$mean_perc_power_lakes)))) +
        scale_y_continuous(limits = c(0, max(max(m1_vs_sum_lake_early_Holocene$mean_perc_power_m1),max(m1_vs_sum_lake_early_Holocene$mean_perc_power_lakes)))) +
        labs(x = paste0("Power-transformed mean percantage (Off-Kamchatka)"),
             y = paste0("Power-transformed mean percantage (Lakes average)"),
             title = "Early to Mid Holocene (6-11.7 ka)") +
        annotate("text",
                 x = Inf, y = -Inf,
                 label = paste0("r = ", m1_vs_sum_lake_early_Holocene_r_txt, ", p ", m1_vs_sum_lake_early_Holocene_p_txt),
                 hjust = 1, vjust = -1,
                 size = 2) +
        theme_minimal() +
        theme(axis.line = element_line(color = "black"),
              axis.ticks = element_line(color = "black"),
              axis.title = element_text(size = 9),
              axis.text = element_text(size = 8),
              plot.title = element_text(size = 10, face = "bold"))
      
      ggsave(paste0(outputpath, "Off-Kamchatka_vs_sum_lakes_summarised_early_Holocene_perc.pdf"), p_early_Holocene_perc, width = 4, height = 4)
    }
    
    #--------------------------------------------------------------------------
    
    # Bering Sea (m2) vs lakes
    {
      m2_vs_sum_lake_early_Holocene <- full_join(m2_early_Holocene, sum_lake_early_Holocene, by = "scientific_name")
      m2_vs_sum_lake_early_Holocene[is.na(m2_vs_sum_lake_early_Holocene)] <- 0
      
      m2_vs_sum_lake_early_Holocene_filter <- bind_rows(
        m2_vs_sum_lake_early_Holocene %>% arrange(desc(mean_perc_m2)) %>% slice_head(n = top_n), 
        m2_vs_sum_lake_early_Holocene %>% arrange(desc(mean_perc_lakes)) %>% slice_head(n = top_n)) %>% 
        distinct()
    }
    
    # correlation test
    {
      m2_vs_sum_lake_early_Holocene_cor_test <- cor.test(m2_vs_sum_lake_early_Holocene$mean_perc_m2,
                                                         m2_vs_sum_lake_early_Holocene$mean_perc_lakes,
                                                         method = "spearman", exact = FALSE)
      
      m2_vs_sum_lake_early_Holocene_r  <- unname(m2_vs_sum_lake_early_Holocene_cor_test$estimate)
      m2_vs_sum_lake_early_Holocene_p <- m2_vs_sum_lake_early_Holocene_cor_test$p.value
      m2_vs_sum_lake_early_Holocene_r_txt <- sprintf("%.3f", m2_vs_sum_lake_early_Holocene_r)
      m2_vs_sum_lake_early_Holocene_p_txt <- ifelse(m2_vs_sum_lake_early_Holocene_p < 0.001, "< 0.001", sprintf("= %.3f", m2_vs_sum_lake_early_Holocene_p))
    }
    
    # plot
    {
      p_early_Holocene_perc <- ggplot() +
        geom_abline(intercept = 0, slope = slopes, linewidth = 0.3,
                    linetype = c(2, 1, 2), color = "darkgray") +
        geom_point(data = m2_vs_sum_lake_early_Holocene, 
                   aes(x = mean_perc_power_m2, y = mean_perc_power_lakes),
                   size = 1.2, color = "lightgray",
                   show.legend = FALSE) +
        geom_point(data = m2_vs_sum_lake_early_Holocene_filter, 
                   aes(x = mean_perc_power_m2, y = mean_perc_power_lakes, color = scientific_name),
                   size = 1.2,
                   show.legend = FALSE) +
        geom_text_repel(data = m2_vs_sum_lake_early_Holocene_filter, 
                        aes(x = mean_perc_power_m2, y = mean_perc_power_lakes, label = scientific_name, color = scientific_name),
                        size = 2, alpha = 1, fontface = "italic",
                        box.padding = 0.1,
                        point.padding = 0.3,
                        max.overlaps = Inf,
                        show.legend = FALSE) +
        scale_x_continuous(limits = c(0, max(max(m2_vs_sum_lake_early_Holocene$mean_perc_power_m2),max(m2_vs_sum_lake_early_Holocene$mean_perc_power_lakes)))) +
        scale_y_continuous(limits = c(0, max(max(m2_vs_sum_lake_early_Holocene$mean_perc_power_m2),max(m2_vs_sum_lake_early_Holocene$mean_perc_power_lakes)))) +
        labs(x = paste0("Power-transformed mean percantage (Bering Sea)"),
             y = paste0("Power-transformed mean percantage (Lakes average)"),
             title = "Early Holocene (6-11.7 ka)") +
        annotate("text",
                 x = Inf, y = -Inf,
                 label = paste0("r = ", m2_vs_sum_lake_early_Holocene_r_txt, ", p ", m2_vs_sum_lake_early_Holocene_p_txt),
                 hjust = 1, vjust = -1,
                 size = 2) +
        theme_minimal() +
        theme(axis.line = element_line(color = "black"),
              axis.ticks = element_line(color = "black"),
              axis.title = element_text(size = 9),
              axis.text = element_text(size = 8),
              plot.title = element_text(size = 10, face = "bold"))
      
      ggsave(paste0(outputpath, "Bering_Sea_vs_sum_lakes_summarised_early_Holocene_perc.pdf"), p_early_Holocene_perc, width = 4, height = 4)
    }
  }
  
  # Mid to Late Holocene
  print("Mid to Late Holocene: only Off-Kamchatka")
  {
    sum_lake_late_Holocene <- perc_lake %>%
      filter(age <= 6000) %>%
      group_by(core, scientific_name) %>%
      summarise(mean_perc_core = mean(percentage),
                .groups = "drop") %>% 
      group_by(scientific_name) %>%
      summarise(mean_perc_lakes = mean(mean_perc_core),
                mean_perc_power_lakes = mean_perc_lakes^lambda)
    
    m1_late_Holocene <- perc_marine %>%
      filter(core == marine_core[[1]]) %>%
      filter(age <= 6000) %>%
      group_by(scientific_name) %>%
      summarise(mean_perc_m1 = mean(percentage),
                mean_perc_power_m1 = mean_perc_m1^lambda)

    #---------------------------------------------------------------------------
    
    # Off-Kamchatka (m1) vs sum lakes
    {
      m1_vs_sum_lake_late_Holocene <- full_join(m1_late_Holocene, sum_lake_late_Holocene, by = "scientific_name")
      m1_vs_sum_lake_late_Holocene[is.na(m1_vs_sum_lake_late_Holocene)] <- 0
      
      m1_vs_sum_lake_late_Holocene_filter <- bind_rows(
        m1_vs_sum_lake_late_Holocene %>% arrange(desc(mean_perc_m1)) %>% slice_head(n = top_n), 
        m1_vs_sum_lake_late_Holocene %>% arrange(desc(mean_perc_lakes)) %>% slice_head(n = top_n)) %>% 
        distinct()
    }
    
    # correlation test
    {
      m1_vs_sum_lake_late_Holocene_cor_test <- cor.test(m1_vs_sum_lake_late_Holocene$mean_perc_m1,
                                                        m1_vs_sum_lake_late_Holocene$mean_perc_lakes,
                                                        method = "spearman", exact = FALSE)
      
      m1_vs_sum_lake_late_Holocene_r  <- unname(m1_vs_sum_lake_late_Holocene_cor_test$estimate)
      m1_vs_sum_lake_late_Holocene_p <- m1_vs_sum_lake_late_Holocene_cor_test$p.value
      m1_vs_sum_lake_late_Holocene_r_txt <- sprintf("%.3f", m1_vs_sum_lake_late_Holocene_r)
      m1_vs_sum_lake_late_Holocene_p_txt <- ifelse(m1_vs_sum_lake_late_Holocene_p < 0.001, "< 0.001", sprintf("= %.3f", m1_vs_sum_lake_late_Holocene_p))
    }
    
    # plot
    {
      p_late_Holocene_perc <- ggplot() +
        geom_abline(intercept = 0, slope = slopes, linewidth = 0.3,
                    linetype = c(2, 1, 2), color = "darkgray") +
        geom_point(data = m1_vs_sum_lake_late_Holocene, 
                   aes(x = mean_perc_power_m1, y = mean_perc_power_lakes),
                   size = 1.2, color = "lightgray",
                   show.legend = FALSE) +
        geom_point(data = m1_vs_sum_lake_late_Holocene_filter, 
                   aes(x = mean_perc_power_m1, y = mean_perc_power_lakes, color = scientific_name),
                   size = 1.2,
                   show.legend = FALSE) +
        geom_text_repel(data = m1_vs_sum_lake_late_Holocene_filter, 
                        aes(x = mean_perc_power_m1, y = mean_perc_power_lakes, label = scientific_name, color = scientific_name),
                        size = 2, alpha = 1, fontface = "italic",
                        box.padding = 0.1,
                        point.padding = 0.3,
                        max.overlaps = Inf,
                        show.legend = FALSE) +
        scale_x_continuous(limits = c(0, max(max(m1_vs_sum_lake_late_Holocene$mean_perc_power_m1),max(m1_vs_sum_lake_late_Holocene$mean_perc_power_lakes)))) +
        scale_y_continuous(limits = c(0, max(max(m1_vs_sum_lake_late_Holocene$mean_perc_power_m1),max(m1_vs_sum_lake_late_Holocene$mean_perc_power_lakes)))) +
        labs(x = paste0("Power-transformed mean percantage (Off-Kamchatka)"),
             y = paste0("Power-transformed mean percantage (Lakes average)"),
             title = "Mid to Late Holocene (0-6 ka)") +
        annotate("text",
                 x = Inf, y = -Inf,
                 label = paste0("r = ", m1_vs_sum_lake_late_Holocene_r_txt, ", p ", m1_vs_sum_lake_late_Holocene_p_txt),
                 hjust = 1, vjust = -1,
                 size = 2) +
        theme_minimal() +
        theme(axis.line = element_line(color = "black"),
              axis.ticks = element_line(color = "black"),
              axis.title = element_text(size = 9),
              axis.text = element_text(size = 8),
              plot.title = element_text(size = 10, face = "bold"))
      
      ggsave(paste0(outputpath, "Off-Kamchatka_vs_sum_lakes_summarised_late_Holocene_perc.pdf"), p_late_Holocene_perc, width = 4, height = 4)
    }
  }
}