#-------------------------------------------------------------------------------
# 6 Stratigraphic plot
#-------------------------------------------------------------------------------

# This script assumes that all required input files are available locally.
# Input/output directories must be specified by the user.

# Input files:
# 1. Marine QC-filtered reads data (reads_marine_qc_richness10.csv)
# 2. Taxon contribution to Hill N2 diversity (alpha_div_contri.xlsx)

#-------------------------------------------------------------------------------

rm(list=ls())

library(readxl)
library(tidyverse)
library(tidypaleo)
library(vegan)
library(rioja)
library(ggdendro)
library(patchwork)

### GENERAL SETTINGS ###
{
  # set working directories:
  inputpath  <- "YOUR_INPUT_DIRECTORY/"
  outputpath <- "YOUR_OUTPUT_DIRECTORY/"
  
  marine_core <- c("SO201-2-12KL", "SO202-18-3-6")
}

### 1 Load data and calculate percentage ####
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
}

### 2 Load top taxa, set group and order ####
{
  # load top 30
  top_30_taxa <- read_xlsx(paste0(outputpath, "alpha_div_contri.xlsx")) %>% 
    filter(rank_contri <= 30) %>%
    pull(scientific_name)
  
  print(top_30_taxa)
  
  # set group 
  top_30_taxa <- data.frame(
    scientific_name = c(
      "Picea", 
      "Alnus", "Betula", "Populus",
      "Saliceae", "Dryas", "Alnus alnobetula", "Empetrum nigrum", "Vaccinium", "Rhododendron tomentosum", "Spiraeeae", "Rosoideae", "Arctous rubra",
      "Papaver", "Bistorta vivipara", "Anthemideae", "Oxyria digyna", "Pooideae", "Saxifraga", "Saxifraga hirculus", "Apioideae", "Pyrola", "Astragalus", "Potentilla", "Draba",
      "Athyrium sect. Athyrium", "Matteuccia struthiopteris", "Phegopteris connectilis", "Dryopteris", 
      "Sphagnum"                                                          
    ),
    group = c(
      rep("Conifer", 1),
      rep("Tree", 3),
      rep("Shrub", 9),
      rep("Herb", 12),
      rep("Fern", 4),
      "Moss"
    )
  )
  
  # ordered based on weighted mean age calculated within the overlapping interval
  age_range <- perc_marine %>%
    group_by(core) %>%
    summarise(max_age = max(age), min_age = min(age))
  
  overlap_min <- max(age_range$min_age)
  overlap_max <- min(age_range$max_age)
  
  main_taxa_perc_age_overlap <- perc_marine %>%
    select(-best_family, -depth, -core, -reads) %>%
    filter(age >= overlap_min & age <= overlap_max) %>%
    pivot_wider(names_from = scientific_name,
                values_from = percentage,
                values_fill = 0) %>%
    column_to_rownames(var = "age") %>%
    select(any_of(top_30_taxa$scientific_name))
  
  # sort by WA and groups
  wa_values <- apply(main_taxa_perc_age_overlap, 2, function(x) weighted.mean(as.numeric(rownames(main_taxa_perc_age_overlap)), x))
  
  taxon_info <- data.frame(scientific_name = names(wa_values), wa = wa_values) %>%
    left_join(top_30_taxa, by = "scientific_name") %>%
    mutate(group = replace_na(group, "Others")) %>%
    # sort by Tree -> Shrub -> Herb -> Fern -> Moss
    arrange(factor(group, levels = c("Conifer", "Tree", "Shrub", "Herb", "Fern", "Moss", "Others")), wa)
}

### 3 CONISS ####
for(i in 1:length(marine_core)){
  
  # CONISS
  {
    # select core and transform to wide format
    wide_perc_age <- perc_marine %>%
      filter(core == marine_core[[i]]) %>%
      select(-best_family, -depth, -core, -reads) %>%
      pivot_wider(names_from = scientific_name,
                  values_from = percentage,
                  values_fill = 0)
    
    sample_ages <- sort(unique(wide_perc_age$age))
    
    # prepare data for CONISS
    wide_data <- wide_perc_age %>%
      distinct(age, .keep_all = TRUE) %>%
      arrange(age) %>%
      column_to_rownames(var = "age")
    wide_data_trans <- decostand(wide_data, method = "hellinger")
    
    # CONISS
    diss <- dist(wide_data_trans)
    coniss_res <- chclust(diss, method="coniss")
    
    # test plot
    par(mar = c(8, 4, 4, 2)) 
    plot(coniss_res, hang = -1, 
         main = "CONISS Dendrogram", 
         labels = wide_data$age,
         cex = 0.7) # cex 缩小字体大小，0.7 表示原大小的 70%
    
    # Broken Stick Model -> zone number
    bstick(coniss_res)
    
    zones <- cutree(coniss_res, k = 4)
    zone_ages <- tapply(sample_ages, zones, max)
    zone_ages <- zone_ages[zone_ages < max(sample_ages)]
  }
  
  # set up plotting
  {
    main_taxa_perc_age <- wide_perc_age %>%
      select(any_of(top_30_taxa$scientific_name))
    
    main_taxa_sorted <- main_taxa_perc_age[, taxon_info$scientific_name]
    
    df_long <- main_taxa_sorted %>%
      as.data.frame() %>%
      mutate(age = wide_perc_age$age) %>%
      pivot_longer(
        -age,
        names_to  = "scientific_name",
        values_to = "percentage"
      ) %>%
      left_join(top_30_taxa, by = "scientific_name") %>%
      mutate(scientific_name = factor(scientific_name, levels = colnames(main_taxa_sorted)))
    
    # set color
    group_colors <- c("Conifer" = "#2E7D32",
                      "Tree" = "#2E7D32",
                      "Shrub" = "#81C784",
                      "Herb" = "#F9A825",
                      "Fern" = "#00796B",
                      "Moss" = "#8D6E63")    
    col_list <- group_colors[taxon_info$group]
    
    # set italic
    make_labels <- function(x) {
      sapply(x, function(name) {
        name <- as.character(name)
        if (grepl("sect\\.", name)) {
          parts <- strsplit(name, " ")[[1]]
          return(paste0(
            "italic(", parts[1], ")~'sect.'~italic(", parts[3], ")"
          ))
        }
        if (grepl("ae$", name)) return(name)
        words <- strsplit(name, " ")[[1]]
        if (length(words) == 1) {
          return(paste0("italic(", words[1], ")"))
        } else if (length(words) == 2) {
          return(paste0("italic(", words[1], "~", words[2], ")"))
        } else {
          return(name)
        }
      }, USE.NAMES = TRUE)
    }
    labels <- make_labels(top_30_taxa$scientific_name)
    
    agebreaks <- 2000
    
    age_min_rounded <- floor(min(sample_ages)/agebreaks)*agebreaks
    age_max_rounded <- ceiling(max(sample_ages)/agebreaks)*agebreaks
    y_limit <- c(age_max_rounded, age_min_rounded)  
    
    facet_limits <- df_long %>%
      group_by(scientific_name) %>%
      summarize(max_p = max(percentage, na.rm = TRUE),
                x_limit_high = max(10, ceiling(max_p / 10) * 10),
                age = 0)
  }
  
  # plot
  {
    p_strat <- ggplot(df_long, aes(x = percentage, y = age)) +
      
      geom_blank(data = facet_limits, aes(x = x_limit_high, y = age)) +
      
      geom_hline(yintercept = zone_ages, color = "black", linetype = "dashed", linewidth = 0.2) +
    
      geom_lineh_exaggerate(color = "grey50", exaggerate_x = 5, linetype = "solid", linewidth = 0.2, show.legend = F) +  
      
      geom_areah(aes(fill = group), show.legend = F) +  

      geom_point(data = subset(df_long, percentage > 0 & percentage < 0.2), 
                 aes(x = 1, y = age), shape = 124, size = 1, color = "grey50") +
      
      annotate("segment", x = 0, xend = 0, y = min(y_limit), yend = max(y_limit),
               color = "black", linewidth = 0.2) +
      
      facet_grid(~scientific_name, scales = "free_x", space = "free_x",
                 # labeller = labeller(scientific_name = as_labeller(labels, label_parsed))
                 ) +
      
      scale_y_reverse(name = "Age (ka)", 
                      breaks = seq(age_min_rounded, age_max_rounded, by = agebreaks),
                      labels = seq(age_min_rounded, age_max_rounded/1000, agebreaks/1000),
                      limits = y_limit, expand = c(0, 0)) +
      
      scale_x_continuous(expand = expansion(add = c(2, 0)), 
                         breaks = seq(0, 100, by = 10),
                         labels = function(x) ifelse(x %in% c(20, 40, 60, 80, 100), as.character(x), "")) +
      
      xlab("Relative abundance (%)") +
      scale_color_manual(values = group_colors) +
      scale_fill_manual(values = group_colors) +
      
      theme_minimal() +
      theme(
        strip.text.x = element_text(size = 10, hjust = 0, vjust = 0.5, angle = 90),
        strip.background = element_blank(), 
        
        axis.line.x = element_line(color = "black", linewidth = 0.3),
        axis.line.y = element_line(color = "black", linewidth = 0.3),
        axis.ticks = element_line(color = "black", linewidth = 0.3),
        
        axis.text.x = element_text(size = 8, angle = 0),
        axis.text.y = element_text(size = 10), 
        axis.title = element_text(size = 10),
        
        panel.spacing.x = unit(2, "mm"),
        panel.grid = element_blank(),
        axis.ticks.length = unit(1, "mm"),
      )
    
    # -------------------------------
    
    dend <- dendro_data(coniss_res)
    
    dend$segment
    
    dend$segments$x <- approx(1:length(sample_ages), sample_ages, xout = dend$segments$x)$y
    dend$segments$xend <- approx(1:length(sample_ages), sample_ages, xout = dend$segments$xend)$y  
    
    dend$segment
    
    p_dend <- ggplot(segment(dend)) +
      geom_segment(
        aes(x = y, y = x, xend = yend, yend = xend),
        linewidth = 0.3
      ) +
      scale_y_reverse(limits = y_limit, expand = c(0, 0))+
      labs(title = "CONISS") +
      theme_minimal() +
      theme(
        axis.title = element_blank(),
        panel.grid = element_blank(),
        axis.line.x = element_line(color = "black", linewidth = 0.3),
        axis.ticks.x = element_line(), 
        axis.text.x = element_text(size = 10),
        axis.ticks.y = element_blank(),
        axis.text.y = element_blank(),
        plot.title = element_text(size = 10, face = "bold", hjust = 0.5, vjust = -70)
      )
    
    # ------------------------------
    
    p_combined <- p_strat + p_dend + 
      plot_layout(widths = c(9, 1), guides = "collect") +
      plot_annotation(title = ifelse(i==1, "(a) Off-Kamchatka", "(b) Bering Sea"),
                      theme = theme(plot.title = element_text(size = 16, face = "bold", hjust = 0))) + 
      theme(plot.margin = margin(5, 5, 5, 5))
    
    ggsave(p_combined, file=paste0(outputpath, marine_core[[i]], "_stratigraphic_plot_scientific_name_top_30_Hill_N2.jpg"), width = 30, height = 15, units = "cm")
    ggsave(p_combined, file=paste0(outputpath, marine_core[[i]], "_stratigraphic_plot_scientific_name_top_30_Hill_N2.pdf"), width = 30, height = 15, units = "cm")
    
  }
}