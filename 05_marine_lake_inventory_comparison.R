# ------------------------------------------------------------------------------
# 5 Inventory comparison, marine vs lacustrine (shared/unique and Sørensen)
# ------------------------------------------------------------------------------

# This script assumes that all required input files are available locally.
# Input/output directories must be specified by the user.

# Input files:
# 1. SRS reads data (SRS_reads_all_samples_qc_richness10.csv)

# ------------------------------------------------------------------------------

rm(list=ls())

library(dplyr)
library(tidyr)
library(tibble)
library(ggplot2)
library(stringr)
library(vegan)

### GENERAL SETTINGS ###
{
  # set working directories:
  inputpath  <- "YOUR_INPUT_DIRECTORY/"
  outputpath <- "YOUR_OUTPUT_DIRECTORY/"
  
  marine_core <- c("SO201-2-12KL", "SO202-18-3-6")
  
  lake_core <- c("Salmon Lake_EN22502","E5_E5","Ilirney_16-KP-01-L02-Long3",
                 "Emanda_Co1412","Bilyakh_PG1755","Rauchuagytgyn_EN18218",
                 "Ulu_EN21103","Ilirney_EN18208","Levinson-Lessing_Co1401")
  
  # set time slice resolution
  bin_size <- 2000
}

### 1 Load data ####
SRS_all_35k <- read.csv(paste0(inputpath, "SRS_reads_all_samples_qc_richness10.csv"))

### 2 Core-level richness, overlap and Sørensen (resample to balance the number of samples) ####
{
  # 2.1 check coverage of the cores, rounded to the 2kyr scale
  {
    SRS_marine_35k <- SRS_all_35k %>%
      filter(core %in% marine_core) %>%
      mutate(sample_id = paste(core, age, sep="__"))
    
    marine_coverage <- SRS_marine_35k %>%
      distinct(core, age) %>%
      group_by(core) %>%
      summarise(age_min = min(age, na.rm=TRUE),
                age_max = max(age, na.rm=TRUE),
                n_samples = n(),
                .groups="drop") %>%
      mutate(age_min_round = floor(age_min / bin_size) * bin_size,
             age_max_round = ceiling(age_max / bin_size) * bin_size) %>%
      arrange(core)
    
    print(marine_coverage)
  }
  # Analyses will be conducted at the core scale within the analysed age intervals:
  # off-Kamchatka core: 20–0 ka; Bering Sea core: 26–6 ka
  
  # 2.2 marine core vs single lake core, marine core vs pooled lake data
  {
    # Prepare for bootstrap
    {
      SRS_all_35k_ids <- SRS_all_35k %>%
        mutate(sample_id = paste(core, age, sep="__"))
      
      # sample meta
      sample_meta <- SRS_all_35k_ids %>%
        distinct(core, sample_id, age)
      
      # sample_taxa
      sample_taxa_all <- SRS_all_35k_ids %>%
        filter(SRS_counts > 0) %>%
        distinct(core, sample_id, scientific_name) %>%
        group_by(core, sample_id) %>%
        summarise(taxa = list(scientific_name), .groups="drop")
      
      # named list: sample_id -> taxa vector
      taxa_map_all <- sample_taxa_all %>%
        select(sample_id, taxa) %>%
        distinct() %>%
        deframe()
      
      # containers
      res_single_lake <- list()
      res_pooled_avail <- list()
    }

    # bootstrap setting
    bootstrap <- 1000
    set.seed(44)
    
    for (mc in marine_core) {
      
      # ---- marine time coverage (rounded) ----
      mc_cov <- marine_coverage %>% filter(core == mc)
      mc_start <- mc_cov$age_min_round
      mc_end   <- mc_cov$age_max_round
      
      # ---- sample pools in this marine interval ----
      # marine sample pool
      mc_sample_ids <- sample_meta %>%
        filter(core == mc, age >= mc_start, age <= mc_end) %>%
        pull(sample_id)
      
      # lake sample pools (available within marine interval)
      lake_ids_tbl <- sample_meta %>%
        filter(core %in% lake_core, age >= mc_start, age <= mc_end) %>%
        group_by(core) %>%
        summarise(sample_ids = list(sample_id),
                  n_samples = length(sample_id),
                  .groups="drop")
      
      # named list: lake core -> sample_id vector
      lake_sample_ids_map <- lake_ids_tbl %>%
        select(core, sample_ids) %>%
        deframe()
      
      # the minimum sample number among the cores
      k <- min(
        length(mc_sample_ids),
        min(lake_ids_tbl$n_samples)
      )
      
      message("\n", mc,
              " | interval = [", mc_start, ", ", mc_end, "]",
              "\n", k, " (the minimum sample number among the cores) will be drawn from each core")
      
      # ---------------------------
      # 1) marine vs single lakes (each lake uses its OWN overlap within [mc_start, mc_end])
      # ---------------------------
      for (lc in lake_core) {
        
        # lake coverage within marine interval (actual min/max age -> rounded)
        lc_range <- sample_meta %>%
          filter(core == lc, age >= mc_start, age <= mc_end) %>%
          summarise(lc_min = min(age), lc_max = max(age))
        
        # skip lakes with no samples in the interval
        if (is.infinite(lc_range$lc_min) || is.infinite(lc_range$lc_max)) next
        
        lc_start <- floor(lc_range$lc_min/bin_size) * bin_size
        lc_end   <- ceiling(lc_range$lc_max/bin_size) * bin_size
        
        # overlap for this lake vs this marine core
        ov_start <- max(mc_start, lc_start)
        ov_end   <- min(mc_end, lc_end)
        
        # lake sample pool within its overlap
        lc_sample_ids <- sample_meta %>%
          filter(core == lc, age >= ov_start, age <= ov_end) %>%
          pull(sample_id)
        
        if (length(lc_sample_ids) < k) {
          stop(paste0(
            lc,
            " has only ",
            length(lc_sample_ids),
            " samples in overlap interval, but k = ",
            k
          ))
        }
        
        message("  ", mc, " vs ", lc)
        
        for (b in seq_len(bootstrap)) {
          
          draw_mc <- sample(mc_sample_ids, k, replace=FALSE)
          draw_lc <- sample(lc_sample_ids, k, replace=FALSE)
          
          taxa_mc <- unique(unlist(taxa_map_all[draw_mc], use.names=FALSE))
          taxa_lc <- unique(unlist(taxa_map_all[draw_lc], use.names=FALSE))
          
          shared <- length(intersect(taxa_mc, taxa_lc))
          uniq_mc <- length(setdiff(taxa_mc, taxa_lc))
          uniq_lc <- length(setdiff(taxa_lc, taxa_mc))
          
          res_single_lake[[length(res_single_lake)+1]] <- data.frame(
            marine_core = mc,
            lake_core = lc,
            k = k,
            iter = b,
            overlap_start = ov_start,
            overlap_end = ov_end,
            richness_marine = length(taxa_mc),
            richness_lake = length(taxa_lc),
            shared_taxa = shared,
            unique_marine = uniq_mc,
            unique_lake = uniq_lc,
            shared_prop_in_marine = shared / length(taxa_mc),
            shared_prop_in_lake = shared / length(taxa_lc),
            sorensen = 2 * shared / (2 * shared + uniq_mc + uniq_lc)
          )
        } # end bootstrap loop
        
      } # end for each lake core
      
      # ---------------------------
      # 2) marine vs pooled (available-overlap pooled; only lakes with enough samples participate)
      #    pooled defined at the marine interval level, not common overlap.
      # ---------------------------
      lakes_used <- lake_ids_tbl$core
      n_lakes_used <- length(lakes_used)
      
      for (b in seq_len(bootstrap)) {
        
        draw_mc <- sample(mc_sample_ids, k, replace=FALSE)
        taxa_mc <- unique(unlist(taxa_map_all[draw_mc], use.names=FALSE))
        
        pooled_sets <- vector("list", n_lakes_used)
        for (i in seq_along(lakes_used)) {
          lc <- lakes_used[i]
          draw_lc <- sample(lake_sample_ids_map[[lc]], k, replace=FALSE)
          pooled_sets[[i]] <- unique(unlist(taxa_map_all[draw_lc], use.names=FALSE))
        }
        taxa_pool <- unique(unlist(pooled_sets, use.names=FALSE))
        
        shared <- length(intersect(taxa_mc, taxa_pool))
        uniq_mc <- length(setdiff(taxa_mc, taxa_pool))
        uniq_pool <- length(setdiff(taxa_pool, taxa_mc))
        
        res_pooled_avail[[length(res_pooled_avail)+1]] <- data.frame(
          marine_core = mc,
          pooled = "available",
          k = k,
          iter = b,
          interval_start = mc_start,
          interval_end = mc_end,
          n_lakes_used = n_lakes_used,
          richness_marine = length(taxa_mc),
          richness_pooled = length(taxa_pool),
          shared_taxa = shared,
          unique_marine = uniq_mc,
          unique_pooled = uniq_pool,
          containment_marine_in_pooled = shared / length(taxa_mc),
          sorensen = 2 * shared / (2 * shared + uniq_mc + uniq_pool)
        )
      } # end bootstrap loop
      
    } # end for each marine core
    
    boot_single_lake <- bind_rows(res_single_lake)
    boot_pooled_available <- bind_rows(res_pooled_avail)
    
    # Summary
    {
      # marine core vs single lake
      {
        single_sum <- boot_single_lake %>%
          group_by(marine_core, lake_core, k) %>%
          summarise(
            richness_marine_med = median(richness_marine),
            richness_marine_lwr = quantile(richness_marine, 0.025),
            richness_marine_upr = quantile(richness_marine, 0.975),
            richness_lake_med = median(richness_lake),
            richness_lake_lwr = quantile(richness_lake, 0.025),
            richness_lake_upr = quantile(richness_lake, 0.975),
            shared_med = median(shared),
            shared_lwr = quantile(shared, 0.025),
            shared_upr = quantile(shared, 0.975),
            sor_med = median(sorensen),
            sor_lwr = quantile(sorensen, 0.025),
            sor_upr = quantile(sorensen, 0.975),
            shared_prop_in_marine_med = median(shared_prop_in_marine),
            shared_prop_in_marine_lwr = quantile(shared_prop_in_marine, 0.025),
            shared_prop_in_marine_upr = quantile(shared_prop_in_marine, 0.975),
            shared_prop_in_lake_med = median(shared_prop_in_lake),
            shared_prop_in_lake_lwr = quantile(shared_prop_in_lake, 0.025),
            shared_prop_in_lake_upr = quantile(shared_prop_in_lake, 0.975),
            overlap_start = first(overlap_start),
            overlap_end   = first(overlap_end),
            .groups="drop"
          )
        
        single_sum_use_perc <- single_sum %>%
          mutate(shared_prop_in_marine_med = shared_prop_in_marine_med * 100,
                 shared_prop_in_marine_lwr = shared_prop_in_marine_lwr * 100,
                 shared_prop_in_marine_upr = shared_prop_in_marine_upr * 100,
                 shared_prop_in_lake_med = shared_prop_in_lake_med * 100,
                 shared_prop_in_lake_lwr = shared_prop_in_lake_lwr * 100,
                 shared_prop_in_lake_upr = shared_prop_in_lake_upr * 100)
        
        shape_vals <- c(16, 17, 15, 18, 0, 1, 2, 5, 13)
        
        # shared proportion in marine cores vs Sørensen similarity
        {
          p_shared_in_marine <- ggplot(single_sum_use_perc, 
                                       aes(x = shared_prop_in_marine_med, y = sor_med, 
                                           color = lake_core, shape = lake_core)) +
            geom_errorbarh(aes(xmin = shared_prop_in_marine_lwr, xmax = shared_prop_in_marine_upr), 
                           width = 0, alpha = 0.4) +
            geom_errorbar(aes(ymin = sor_lwr, ymax = sor_upr),
                          width = 0, alpha = 0.4) +
            geom_point(size = 2, stroke = 0.8) +
            facet_wrap(~ marine_core) +
            scale_shape_manual(values = shape_vals) +
            scale_x_continuous(labels = function(x) paste0(x, " %")) +
            labs(x = "Proportion of taxa detected in the marine core that are shared with a lake core (median ± 95 % bootstrap interval)",
                 y = "Sørensen similarity (median ± 95 % CI)",
                 colour = "Lake core", shape = "Lake core") +
            theme_classic()
          
          ggsave(paste0(outputpath, "Shared_taxa_prop_in_marine_&_Sørensen_similarity.pdf"), 
                 p_shared_in_marine, width = 24, height = 10, units = "cm", dpi = 300)
        }
        
        # shared proportion in marine cores vs lake richness
        {
          p_sh_in_m_richness_l <- ggplot(single_sum_use_perc, 
                                         aes(x = shared_prop_in_marine_med, y = richness_lake_med, 
                                             color = lake_core, shape = lake_core)) +
            geom_errorbarh(aes(xmin = shared_prop_in_marine_lwr, xmax = shared_prop_in_marine_upr), 
                           width = 0, alpha = 0.4) +
            geom_errorbar(aes(ymin = richness_lake_lwr, ymax = richness_lake_upr), 
                          width = 0, alpha = 0.4) +
            geom_point(size = 2, stroke = 0.8) +
            facet_wrap(~ marine_core) +
            scale_shape_manual(values = shape_vals) +
            scale_x_continuous(labels = function(x) paste0(x, " %")) +
            labs(x = "Proportion of taxa detected in the marine core that are shared with a lake core (median ± 95 % bootstrap interval)",
                 y = "Richness of lake cores (median ± 95 % CI)",
                 colour = "Lake core", shape = "Lake core") +
            theme_classic()
          
          ggsave(paste0(outputpath, "Shared_taxa_prop_in_marine_&_richness_lake.pdf"), 
                 p_sh_in_m_richness_l, width = 24, height = 10, units = "cm", dpi = 300)
        }
        
        # Sørensen similarity vs lake richness
        {
          p_sor_richness_l <- ggplot(single_sum_use_perc, 
                                     aes(x = sor_med, y = richness_lake_med, 
                                         color = lake_core, shape = lake_core)) +
            geom_errorbarh(aes(xmin = sor_lwr, xmax = sor_upr), 
                           width = 0, alpha = 0.4) +
            geom_errorbar(aes(ymin = richness_lake_lwr, ymax = richness_lake_upr), 
                          width = 0, alpha = 0.4) +
            geom_point(size = 2, stroke = 0.8) +
            facet_wrap(~ marine_core) +
            scale_shape_manual(values = shape_vals) +
            scale_x_continuous(labels = function(x) x) +
            labs(x = "Sørensen similarity (median ± 95 % CI)",
                 y = "Richness of lake cores (median ± 95 % CI)",
                 colour = "Lake core", shape = "Lake core") +
            theme_classic()
          
          ggsave(paste0(outputpath, "Sørensen_similarity_&_richness_lake.pdf"), 
                 p_sor_richness_l, width = 24, height = 10, units = "cm", dpi = 300)
        }
      }
      
      # marine core vs pooled
      {
        pooled_counts_sum <- boot_pooled_available %>%
          group_by(marine_core) %>%
          summarise(
            richness_marine_med = median(richness_marine),
            richness_marine_lwr = quantile(richness_marine, 0.025),
            richness_marine_upr = quantile(richness_marine, 0.975),
            
            richness_pooled_med = median(richness_pooled),
            richness_pooled_lwr = quantile(richness_pooled, 0.025),
            richness_pooled_upr = quantile(richness_pooled, 0.975),
            
            shared_med = median(shared_taxa),
            shared_lwr = quantile(shared_taxa, 0.025),
            shared_upr = quantile(shared_taxa, 0.975),
            
            unique_marine_med = median(unique_marine),
            unique_marine_lwr = quantile(unique_marine, 0.025),
            unique_marine_upr = quantile(unique_marine, 0.975),
            
            cont_med = median(containment_marine_in_pooled),
            cont_lwr = quantile(containment_marine_in_pooled, 0.025),
            cont_upr = quantile(containment_marine_in_pooled, 0.975),
            
            sor_sim_med = median(sorensen),
            sor_sim_lwr = quantile(sorensen, 0.025),
            sor_sim_upr = quantile(sorensen, 0.975),
            
            n_lakes_used = first(n_lakes_used),
            interval_start = first(interval_start),
            interval_end   = first(interval_end),
            .groups="drop"
          )
        
        fmt_ci <- function(med, lwr, upr, digits=0) {
          paste0(
            formatC(med, format="f", digits=digits),
            " [",
            formatC(lwr, format="f", digits=digits),
            "–",
            formatC(upr, format="f", digits=digits),
            "]"
          )
        }
        
        pooled_main_table <- pooled_counts_sum %>%
          transmute(
            Marine = marine_core,
            Interval = paste0(interval_start/1000, "–", interval_end/1000, " kyr"),
            `N lakes` = n_lakes_used,
            `Marine richness` = fmt_ci(richness_marine_med, richness_marine_lwr, richness_marine_upr, digits=0),
            `Pooled richness` = fmt_ci(richness_pooled_med, richness_pooled_lwr, richness_pooled_upr, digits=0),
            `Shared taxa`  = fmt_ci(shared_med, shared_lwr, shared_upr, digits=0),
            `Marine-unique` = fmt_ci(unique_marine_med, unique_marine_lwr, unique_marine_upr, digits=0),
            `Shared taxa in marine core (%)` = fmt_ci(cont_med*100, cont_lwr*100, cont_upr*100, digits=3),
            `Sørensen similarity` = fmt_ci(sor_sim_med, sor_sim_lwr, sor_sim_upr, digits=3),
          )
        print(pooled_main_table)
      }
    }
  }
}

### 3 Time-slice overlap and Sørensen (resample to balance the number of samples) ####
{
  # Set up time slice matrix
  {
    SRS_binned <- SRS_all_35k %>%
      mutate(
        sample_id = paste(core, age, sep = "__"),
        bin_start = floor(age / bin_size) * bin_size,
        bin_end   = bin_start + bin_size,
        bin_label = paste0(bin_start, "–", bin_end)
      )
    
    # how many samples in each time bin
    core_bin_samples <- SRS_binned %>%
      distinct(core, bin_start, bin_end, bin_label, sample_id) %>%
      group_by(core, bin_start, bin_end, bin_label) %>%
      mutate(n_samples = n()) %>%
      ungroup() %>%
      arrange(n_samples)
    
    n_draw <- core_bin_samples %>%
      summarise(min_n = min(n_samples)) %>%
      pull(min_n)
    
    print(paste0("min sample number in each bin = ", n_draw))
    
    # The min sample number in each time bin is 1. 
    # We will draw 1 sample from each bin to ensure cross-time and cross-core comparison.
    
    # binned SRS counts matrix（sample × taxa）
    SRS_binned_mat <- SRS_binned %>%
      select(sample_id, scientific_name, SRS_counts) %>%
      pivot_wider(names_from = scientific_name, values_from = SRS_counts, values_fill = 0) %>%
      tibble::column_to_rownames("sample_id") %>%
      as.matrix()
  }
  
  # Set up bootstrap
  {
    bootstrap <- 1000
    set.seed(44)
    
    # pairs：marine coreA/coreB vs lakes + marine coreA/coreB vs POOLED_LAKES 
    pairs <- bind_rows(
      tibble(coreA = marine_core[[1]], coreB = lake_core ),
      tibble(coreA = marine_core[[2]], coreB = lake_core ),
    )
    
    ALL_RES <- list()
  }
  
  # for each pair
  for (p in seq_len(nrow(pairs))) {
    
    coreA <- pairs$coreA[p]
    coreB <- pairs$coreB[p]
    
    message(coreA, " vs ", coreB)
    
    # time bins in this pair
    {
      binsA <- core_bin_samples %>% filter(core == coreA) %>% select(bin_start, sample_id)
      
      # single lake core：nB = sample number in this bin
      binsB <- core_bin_samples %>% filter(core == coreB) %>% select(bin_start, sample_id)
      binsB_count <- binsB %>% count(bin_start, name = "nB")
      
      bins <- full_join(
        binsA %>% count(bin_start, name="nA"),
        binsB_count,
        by = "bin_start"
      ) %>%
        mutate(
          nA = replace_na(nA, 0L),
          nB = replace_na(nB, 0L),
          n  = if_else(nA >= n_draw & nB >= n_draw, as.integer(n_draw), 0L)
        ) %>%
        arrange(bin_start)
    }
    
    res_pair <- list()
    
    # for each bin
    for (i in seq_len(nrow(bins))) {
      
      bs <- bins$bin_start[i]
      nA <- bins$nA[i]; nB <- bins$nB[i]; n <- bins$n[i]
      
      message("[", bs, ",", bs+bin_size, ")")
      
      ## Non-overlapping bins：keep NA rows
      if (n == 0) {
        res_pair[[length(res_pair)+1]] <- tibble(
          coreA=coreA, coreB=coreB, bin_start=bs, nA=nA, nB=nB, n=n,
          sor_med=NA_real_, sor_lwr=NA_real_, sor_upr=NA_real_,
          shared_med=NA_real_, shared_lwr=NA_real_, shared_upr=NA_real_,
          unique_A_med=NA_real_, unique_A_lwr=NA_real_, unique_A_upr=NA_real_,
          unique_B_med=NA_real_, unique_B_lwr=NA_real_, unique_B_upr=NA_real_,
          shared_prop_in_A_med=NA_real_, shared_prop_in_A_lwr=NA_real_, shared_prop_in_A_upr=NA_real_,
          shared_prop_in_B_med=NA_real_, shared_prop_in_B_lwr=NA_real_, shared_prop_in_B_upr=NA_real_
        )
        next
      }
      
      idsA <- binsA %>% filter(bin_start == bs) %>% pull(sample_id)
      idsB <- binsB %>% filter(bin_start == bs) %>% pull(sample_id)
      
      # vector initialization
      {
        sor <- numeric(bootstrap)
        shared <- numeric(bootstrap); unique_A <- numeric(bootstrap); unique_B <- numeric(bootstrap)
        shared_prop_in_A <- numeric(bootstrap);  shared_prop_in_B <- numeric(bootstrap)
      }
      
      for (b in seq_len(bootstrap)) {
        
        # resampling
        {
          # marine
          sA <- sample(idsA, n, replace = FALSE)
          vA <- colSums(SRS_binned_mat[sA, , drop = FALSE])  # summarize reads of extracted samples
          
          # single lake core
          sB <- sample(idsB, n, replace = FALSE)
          vB <- colSums(SRS_binned_mat[sB, , drop = FALSE])
        }
        
        mat_bin <- rbind(vA, vB)
        
        # shared/unique taxa
        pa_mat_bin <- decostand(mat_bin, method = "pa")
        shared[b] <- sum(pa_mat_bin[1,] == 1 & pa_mat_bin[2,] == 1)
        unique_A[b]  <- sum(pa_mat_bin[1,] == 1 & pa_mat_bin[2,] == 0)
        unique_B[b]  <- sum(pa_mat_bin[1,] == 0 & pa_mat_bin[2,] == 1)
        
        # proportion of shared taxa
        shared_prop_in_A[b] <- shared[b] / (shared[b] + unique_A[b])
        shared_prop_in_B[b] <- shared[b] / (shared[b] + unique_B[b])
        
        # Sørensen SIMILARITY
        sor[b] = 2 * shared[b] / (2 * shared[b] + unique_A[b] + unique_B[b])
        
      } # end for each bootstrap
      
      # summarize data：median + 95% quantile
      {
        res_pair[[length(res_pair)+1]] <- tibble(
          coreA=coreA, coreB=coreB, bin_start=bs, nA=nA, nB=nB, n=n,
          
          sor_med = median(sor),
          sor_lwr = unname(quantile(sor, 0.025)),
          sor_upr = unname(quantile(sor, 0.975)),
          
          shared_med = median(shared),
          shared_lwr = unname(quantile(shared, 0.025)),
          shared_upr = unname(quantile(shared, 0.975)),
          
          unique_A_med = median(unique_A),
          unique_A_lwr = unname(quantile(unique_A, 0.025)),
          unique_A_upr = unname(quantile(unique_A, 0.975)),
          
          unique_B_med = median(unique_B),
          unique_B_lwr = unname(quantile(unique_B, 0.025)),
          unique_B_upr = unname(quantile(unique_B, 0.975)),
          
          shared_prop_in_A_med = median(shared_prop_in_A),
          shared_prop_in_A_lwr = unname(quantile(shared_prop_in_A, 0.025)),
          shared_prop_in_A_upr = unname(quantile(shared_prop_in_A, 0.975)),
          
          shared_prop_in_B_med = median(shared_prop_in_B),
          shared_prop_in_B_lwr = unname(quantile(shared_prop_in_B, 0.025)),
          shared_prop_in_B_upr = unname(quantile(shared_prop_in_B, 0.975))
        )
      }
    } # end for each time bin
    
    # store the results of each time bin
    ALL_RES[[length(ALL_RES)+1]] <- bind_rows(res_pair)
    
  } # end for each pair
  
  ALL_RES <- bind_rows(ALL_RES) %>%
    arrange(coreA, coreB, bin_start)
  
  # Plot
  {
    plot_df <- ALL_RES %>%
      mutate(age_center = bin_start + bin_size/2,
             lake_core  = coreB)
    
    # plot 1: share proportion (median + 95% CI)
    for (mc in marine_core) {
        
        sub <- plot_df %>%
          filter(coreA == mc) %>%
          mutate(
            lake_core = factor(lake_core,
                               levels = c(sort(unique(as.character(lake_core)))))
          ) %>%
          arrange(lake_core, age_center)
        
        p_share <- ggplot(sub, aes(y = age_center)) +
          geom_segment(aes(x = shared_prop_in_A_lwr, xend = shared_prop_in_A_upr, yend = age_center),
                       linewidth = 0.35, alpha = 0.8) +
          geom_point(aes(x = shared_prop_in_A_med), size = 0.6) +
          geom_path(aes(x = shared_prop_in_A_med, group = lake_core), linewidth = 0.35, color = "black") +
          facet_grid(~ lake_core, scales = "free_x", space = "fixed") +
          scale_y_reverse(limits = c(26000, 0),
                          breaks = rev(seq(0, 26000, by = bin_size)),
                          labels = function(x) x / 1000) +
          labs(title = paste0("shared prop in marine core: ", mc),
               x = "Proportion of shared taxa in the marine core (median ± 95 % bootstrap interval)",
               y = "Age (ka BP)") +
          theme_bw() +
          theme(
            plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
            strip.text.x = element_text(size = 10, hjust = 0, vjust = 0.5, angle = 90),
            strip.background = element_blank(),
            axis.text.x = element_text(size = 8, angle = 90),
            axis.text.y = element_text(size = 10),
            panel.spacing.x = unit(2, "mm")
          )
        
        ggsave(p_share,
               file = paste0(outputpath, "shared_prop_in_marine_core_", mc, "_medianCI.pdf"),
               width = 18, height = 15, units = "cm", limitsize = FALSE)
      }
    
    # plot 2: Sørensen similarity (median + 95% CI)
    {
      q_ref <- plot_df %>%
        filter(!is.na(sor_med)) %>%
        summarise(
          q25 = quantile(sor_med, 0.25, na.rm = TRUE),
          q50 = quantile(sor_med, 0.50, na.rm = TRUE)
        )
      
      q25_sor <- q_ref$q25
      q50_sor <- q_ref$q50
      
      for (mc in marine_core) {
        
        sub <- plot_df %>%
          filter(coreA == mc) %>%
          mutate(
            lake_core = factor(lake_core,
                               levels = c(sort(unique(as.character(lake_core)))))
          ) %>%
          arrange(lake_core, age_center)
        
        p_sor <- ggplot(sub, aes(y = age_center)) +
          geom_segment(aes(x = sor_lwr, xend = sor_upr, yend = age_center),
                       linewidth = 0.35, alpha = 0.8) +
          geom_point(aes(x = sor_med), size = 0.6) +
          geom_path(aes(x = sor_med, group = lake_core), linewidth = 0.35, color = "black") +
          geom_vline(aes(xintercept = q50_sor, color = "50% quantile"),
                     linetype = "solid", linewidth = 1, alpha = 0.5) +
          geom_vline(aes(xintercept = q25_sor, color = "25% quantile"),
                     linetype = "solid", linewidth = 1, alpha = 0.5) +
          facet_grid(~ lake_core, scales = "free_x", space = "fixed") +
          scale_y_reverse(limits = c(26000, 0),
                          breaks = rev(seq(0, 26000, by = bin_size)),
                          labels = function(x) x / 1000) +
          scale_color_manual(name = "Quantiles", values = c("50% quantile" = "#2b83ba", "25% quantile" = "#d7191c")) +
          labs(title = paste0("Sørensen similarity: ", mc),
               x = "Sørensen similarity (median ± 95% CI)",
               y = "Age (ka BP)") +
          theme_bw() +
          theme(
            plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
            strip.text.x = element_text(size = 10, hjust = 0, vjust = 0.5, angle = 90),
            strip.background = element_blank(),
            axis.text.x = element_text(size = 8, angle = 90),
            axis.text.y = element_text(size = 10),
            panel.spacing.x = unit(2, "mm")
          )
        
        ggsave(p_sor,
               file = paste0(outputpath, "Sørensen_", mc, "_medianCI.pdf"),
               width = 20, height = 15, units = "cm", limitsize = FALSE)
      }
    }
  }
}