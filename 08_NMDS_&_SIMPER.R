# ------------------------------------------------------------------------------
# 8 NMDS and SIMPER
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
library(tidyverse)
library(analogue)
library(vegan)
library(ggrepel)
library(mgcv)
library(ggnewscale)
library(grid)

### GENERAL SETTINGS ####
{
  # set working directories:
  inputpath  <- "YOUR_INPUT_DIRECTORY/"
  outputpath <- "YOUR_OUTPUT_DIRECTORY/"
  
  # filtering threshold
  max.perc <- 0.1 # this is %
  n.occ <- 3
  
  # use lake samples since 26000 yr BP 
  age_threshold <- 26000
  
  # top 30 taxa
  top_30_taxa <- read_xlsx(paste0(outputpath, "alpha_div_contri.xlsx")) %>% 
    filter(rank_contri <= 30) %>%
    pull(scientific_name)
  
  # set group for top 30 taxa
  top_30_taxa <- data.frame(
    scientific_name = c(
      "Picea", "Alnus", "Betula", "Populus",
      "Saliceae", "Dryas", "Alnus alnobetula", "Empetrum nigrum", "Vaccinium", "Rhododendron tomentosum", "Spiraeeae", "Rosoideae", "Arctous rubra",
      "Papaver", "Bistorta vivipara", "Anthemideae", "Oxyria digyna", "Pooideae", "Saxifraga", "Saxifraga hirculus", "Apioideae", "Pyrola", "Astragalus", "Potentilla", "Draba",
      "Athyrium sect. Athyrium", "Matteuccia struthiopteris", "Phegopteris connectilis", "Dryopteris", 
      "Sphagnum"                                                          
    ),
    group = c(
      rep("Tree", 4),
      rep("Shrub", 9),
      rep("Herb", 12),
      rep("Fern", 4),
      "Moss"
    )
  )
}

### 1 Load data with quality control, compute percentages ####
{
  reads_marine_qc <- read.csv(paste0(inputpath, "/reads_marine_qc_richness10.csv"))
  reads_lake_qc <- read.csv(paste0(inputpath, "/reads_lake_qc_richness10.csv"))
  
  # calculate percentages
  {
    perc_marine <- reads_marine_qc %>%
      group_by(core, age, depth) %>%
      mutate(percentage = reads / sum(reads) * 100) %>%
      ungroup()
    perc_lake <- reads_lake_qc %>%
      group_by(core, age, depth) %>%
      mutate(percentage = reads / sum(reads) * 100) %>%
      ungroup()
    
    # test if sum percentages is 100
    perc_marine %>%
      group_by(core, age, depth) %>%
      summarise(total = sum(percentage)) %>%
      ungroup() %>%
      filter(abs(total - 100) > 0.01)
    perc_lake %>%
      group_by(core, age, depth) %>%
      summarise(total = sum(percentage)) %>%
      ungroup() %>%
      filter(abs(total - 100) > 0.01)
  }
}

### 2 NMDS ####
{
  # prepare matrix
  {
    marine_matrix <- perc_marine %>%
      mutate(sample_id = paste0(core, "__", age)) %>%
      select(sample_id, scientific_name, percentage) %>%
      pivot_wider(names_from = scientific_name, values_from = percentage,
                  values_fill = 0
      ) %>%
      column_to_rownames("sample_id") 
    
    marine_matrix_filtered <- chooseTaxa(marine_matrix, max.abun = max.perc, n.occ = n.occ) 
    
    lake_matrix <- perc_lake %>%
      mutate(sample_id = paste0(core, "__", age)) %>%
      select(sample_id, scientific_name, percentage) %>%
      pivot_wider(names_from = scientific_name, values_from = percentage,
                  values_fill = 0
      ) %>%
      column_to_rownames("sample_id") 
    
    lake_matrix_filtered <- chooseTaxa(lake_matrix, max.abun = max.perc, n.occ = n.occ) 
    
    # union column names
    all_vars <- union(colnames(lake_matrix_filtered), colnames(marine_matrix_filtered))
    
    marine_matrix_full <- marine_matrix_filtered %>%
      tibble::rownames_to_column("sample") %>%
      add_column(!!!setNames(
        rep(0, length(setdiff(all_vars, colnames(marine_matrix_filtered)))), 
        setdiff(all_vars, colnames(marine_matrix_filtered))
      )) %>%
      select(sample, all_of(all_vars)) %>%
      column_to_rownames("sample")
    
    lake_matrix_full <- lake_matrix_filtered %>%
      rownames_to_column("sample") %>%
      add_column(!!!setNames(
        rep(0, length(setdiff(all_vars, colnames(lake_matrix_filtered)))), 
        setdiff(all_vars, colnames(lake_matrix_filtered))
      )) %>%
      select(sample, all_of(all_vars)) %>%
      column_to_rownames("sample")
    
    rm(all_vars, lake_matrix, marine_matrix)
  }
  
  # 2.1 NMDS with only marine samples
  {
    set.seed(44)
    nmds_marine <- metaMDS(marine_matrix_filtered, distance = "bray", k = 2, trymax = 100)
    
    nmds_marine$stress
    # 0.1839499 (filter 0.1% + 3occ)
    
    stressplot(nmds_marine)
    
    # envfit
    {
      set.seed(44)
      fit <- envfit(nmds_marine, marine_matrix_filtered, permutations = 999)
      
      plant_coords <- as.data.frame(scores(fit, display = "vectors"))
      plant_coords$scientific_name <- rownames(plant_coords)
      plant_coords$r2 <- fit$vectors$r
      plant_coords$p <- fit$vectors$pvals
      
      top_plants <- top_30_taxa %>%
        left_join(plant_coords, by = "scientific_name")
    }
    
    marine_points <- as.data.frame(scores(nmds_marine, display = "sites")) %>%
      rownames_to_column("temp_id") %>%
      separate(temp_id, into = c("core", "age"), sep = "__") %>%
      mutate(age = as.numeric(age)) %>%
      group_by(core) %>%
      arrange(desc(age))
    
    # GAM
    {
      get_parametric_trajectory_gam <- function(df, n_points = 50) {
        if(nrow(df) < 10) return(df %>% arrange(desc(age)))
        
        age_seq <- seq(max(df$age), min(df$age), length.out = n_points)
        
        # Fit GAM trajectories using shrinkage cubic splines (bs = "cs")
        fit_nmds1 <- gam(NMDS1 ~ s(age, bs = "cs", k = 6), data = df)
        fit_nmds2 <- gam(NMDS2 ~ s(age, bs = "cs", k = 6), data = df)
        
        smooth_df <- data.frame(
          age = age_seq,
          NMDS1 = as.numeric(predict(fit_nmds1, newdata = data.frame(age = age_seq))),
          NMDS2 = as.numeric(predict(fit_nmds2, newdata = data.frame(age = age_seq))),
          core = unique(df$core)[1]
        )
        return(smooth_df)
      }
      
      smooth_trajectories <- marine_points %>%
        group_by(core) %>%
        group_split() %>%
        map_dfr(~get_parametric_trajectory_gam(.x))
      }
    
    # plot
    {
      p_nmds <- ggplot() +
        geom_hline(yintercept = 0, linetype = "solid", color = "grey50", size = 0.5) +
        geom_vline(xintercept = 0, linetype = "solid", color = "grey50", size = 0.5) +
        # smooth trajectories
        geom_path(data = smooth_trajectories,
                  aes(x = NMDS1, y = NMDS2, color = core, group = core),
                  linewidth = 1, alpha = 0.4,
                  arrow = arrow(length = unit(0.2, "cm"), type = "open"), show.legend = FALSE) +
        # ages
        geom_text_repel(data = marine_points,
                        aes(x = NMDS1, y = NMDS2, label = age, color = core),
                        size = 2, alpha = 0.8, #fontface = "bold",
                        force = 0.5, force_pull = 10,
                        point.padding = 0,
                        box.padding = 0,
                        min.segment.length = 0) +
        # plants
        geom_text_repel(data = top_plants,
                        aes(x = NMDS1, y = NMDS2, label = scientific_name, color = group),
                        size = 3, fontface = "italic",
                        # force = 0.5, force_pull = 10,
                        point.padding = 0,
                        box.padding = 0.1,
                        min.segment.length = 0.1) +
        scale_color_manual(values = c(
          "SO201-2-12KL" = "#c23b22",
          "SO202-18-3-6" = "#0072B2",
          "Tree" = "#2E7D32",
          "Shrub" = "#81C784",
          "Herb" = "#F9A825",
          "Fern" = "#00796B",
          "Moss" = "#8D6E63",
          "Others" = "#9E9E9E")) +
        theme_bw() +
        coord_fixed()
      
      ggsave(paste0(outputpath, "NMDS_marine_plants.pdf"), p_nmds, width = 20, height = 16, units = "cm", dpi = 300)
    }
  }
  
  # 2.2 NMDS with both marine and lacustrine samples
  {
    # 1 test ----
    
    # NMDS based on lake samples only
    set.seed(44)
    nmds_lake <- metaMDS(lake_matrix_full, distance = "bray", k = 2, trymax = 100)
    
    nmds_lake$stress  # 0.1770015 (filter 0.1% + 3occ)
    
    # joint NMDS based on lake and marine samples
    all_data <- rbind(lake_matrix_full, marine_matrix_full)
    set.seed(44)
    nmds_all <- metaMDS(all_data, distance = "bray", k = 2, trymax = 100)
    
    nmds_all$stress  # 0.1989669 (filter 0.1% + 3occ)
    
    # Extract lake samples from the joint NMDS ordination
    n_lake <- nrow(lake_matrix_full)
    lake_points_in_all <- nmds_all$points[1:n_lake, ]
    
    # Procrustes test:
    # Compare the NMDS configuration obtained from lake samples alone with the lake subset extracted from the combined ordination.
    # This assesses whether inclusion of marine samples alters the relative arrangement of lake samples.
    set.seed(44)
    validation_test <- protest(X = nmds_lake, Y = lake_points_in_all, permutations = 999)
    
    print(validation_test)
    
    # 2 Points and GAM fit ----
    
    # extract points
    {
      df_lake_nmds <- as.data.frame(lake_points_in_all) %>%
        rownames_to_column("temp_id") %>%
        separate(temp_id, into = c("core", "age"), sep = "__") %>%
        mutate(age = as.numeric(age)) %>%
        group_by(core) %>%
        arrange(desc(age))
      
      n_total <- nrow(nmds_all$points)
      marine_points_in_all <- nmds_all$points[(n_lake + 1):n_total, ]
      
      df_marine_nmds <- as.data.frame(marine_points_in_all) %>%
        rownames_to_column("temp_id") %>%
        separate(temp_id, into = c("core", "age"), sep = "__") %>%
        mutate(age = as.numeric(age)) %>%
        group_by(core) %>%
        arrange(desc(age))
      
    }
    
    # GAM
    {
      get_nmds_trajectory <- function(df, n_points = 100) {
        df <- df %>% arrange(desc(age)) %>% filter(!is.na(MDS1))
        if(nrow(df) < 7) return(NULL)
        
        fit_x <- gam(MDS1 ~ s(age, bs = "cs", k = 6), data = df)
        fit_y <- gam(MDS2 ~ s(age, bs = "cs", k = 6), data = df)
        
        age_seq <- seq(max(df$age), min(df$age), length.out = n_points)
        
        data.frame(
          age = age_seq,
          MDS1 = as.numeric(predict(fit_x, newdata = data.frame(age = age_seq))),
          MDS2 = as.numeric(predict(fit_y, newdata = data.frame(age = age_seq))),
          core = unique(df$core)[1]
        )
      }
      
      marine_nmds_trajectories <- df_marine_nmds %>%
        group_by(core) %>%
        group_split() %>%
        map_dfr(~get_nmds_trajectory(.x))
      }
    
    # 3 plot
    p_nmds_all <- ggplot() +
      geom_hline(yintercept = 0, linetype = "solid", color = "grey50", size = 0.5) +
      geom_vline(xintercept = 0, linetype = "solid", color = "grey50", size = 0.5) +
      geom_point(data = df_lake_nmds,
                 aes(x = MDS1, y = MDS2, color = age, shape = core),
                 size = 2, alpha = 1) +
      scale_color_gradientn(colors = c("#fff178", "#FFB300", "#A52A2A"), name = "Lake Age\n(yr BP)") +
      scale_shape_manual(values = 0:25) +
      new_scale_color() +
      geom_point(data = df_marine_nmds,
                 aes(x = MDS1, y = MDS2, color = core),
                 size = 2, alpha = 1) +
      # smooth trajectories
      geom_path(data = marine_nmds_trajectories,
                aes(x = MDS1, y = MDS2, color = core, group = core),
                linewidth = 1, alpha = 0.5,
                arrow = arrow(length = unit(0.2, "cm"), type = "open"), show.legend = FALSE) +
      coord_cartesian(xlim = c(-1.5, 1.5), ylim = c(-1.5, 1.5)) +
      theme_bw() +
      labs(title = "(a) NMDS ordination",
           x = "NMDS1", y = "NMDS2") +
      theme(legend.position = "right",
            panel.grid = element_blank())
    
    ggsave(paste0(outputpath, 
                  "NMDS_both_samples_since_", age_threshold, 
                  "_r=", round(validation_test$t0,3), 
                  "_stress=", round(nmds_all$stress,3), ".pdf"), 
           p_nmds_all, width = 22, height = 18, units = "cm", dpi = 300)
  }
}

### 3 SIMPER (species contributions to marine–lacustrine dissimilarity) ####
{
  matrix_with_type <- rbind(marine_matrix_full %>% mutate(type = "marine"), 
                            lake_matrix_full %>% mutate(type = "lake"))
  
  comm <- matrix_with_type[, -which(colnames(matrix_with_type)=="type")]
  group <- matrix_with_type$type
  
  sim <- simper(comm, group, permutations=0)
  sim_df <- data.frame(
    scientific_name = sim$marine_lake$species,
    average         = sim$marine_lake$average[sim$marine_lake$species],
    sd              = sim$marine_lake$sd[sim$marine_lake$species],
    ratio           = sim$marine_lake$ratio[sim$marine_lake$species],
    ava             = sim$marine_lake$ava[sim$marine_lake$species],
    avb             = sim$marine_lake$avb[sim$marine_lake$species],
    cumsum          = sim$marine_lake$cusum[sim$marine_lake$species])
  
  sim_df <- sim_df %>% mutate(contri_perc = average / sum(average) * 100)
  rownames(sim_df) <- NULL
  
  # select top 80%
  top_species_0.8 <- sim_df %>% filter(cumsum <= 0.8) %>% arrange(cumsum) %>%
    mutate(scientific_name = factor(scientific_name, levels = scientific_name))
  
  p_contri_0.8 <- ggplot(top_species_0.8, aes(x = scientific_name, y = contri_perc)) +
    geom_col(fill="steelblue") +
    labs(title = "(b) SIMPER",
         x = "Scientific name", y = "Contribution to Bray-Curtis (%)") +
    scale_y_continuous(limits = c(0, 30), breaks = seq(0, 30, 5), expand = c(0, 0)) +
    theme_classic() +
    theme(axis.text.x = element_text(size = 6, angle = 60, hjust = 1),
          axis.text.y = element_text(size = 7),
          axis.title = element_text(size = 7),
          plot.title = element_text(size= 8)) +
    theme(plot.margin = unit(c(0.5,0.5,0.5,0.5),"cm"))
  
  ggsave(paste0(outputpath, "SIMPER_samples_since_", age_threshold, "_top_0.8_contri.pdf"), 
         p_contri_0.8, width = 22, height = 10, units = "cm", dpi = 300)
  
}