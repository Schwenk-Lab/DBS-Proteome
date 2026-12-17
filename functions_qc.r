### Functions for QC

# Make table1 table
make_table1 <- function(metadata) {
  metadata$samp_info %>%
    distinct(samplenum, age, sex, nicotine, medicine, herbal, sample2centrifuge,
             centrifuge2freezer, time_centrifugation, sample2freezer) %>%
    select(-samplenum) %>%
    table1(~ . | sex, data = .)
}

# Get median CV (of two individuals) for each assay and sample type
get_median_cv <- function(cv) {
  summarise(cv, Plasma = median(c(Plasma_1, Plasma_2), na.rm = TRUE),
            DBS = median(c(DBS_1, DBS_2), na.rm = TRUE),
            .by = protein)
}

# Compute protein CVs
compute_cvs <- function(data_in, metadata) {
  data_in %>%
    # Get technical replicates for computing CVs
    add_metadata(metadata, c("samplenum", "replicate", "sampletype"), names_to = "protein") %>%
    filter(replicate) %>% select(-replicate) %>%
    # Linearise before computing CVs
    mutate(value = 2**value) %>%
    summarise(cv = sd(value, na.rm = FALSE) / mean(value, na.rm = FALSE) * 100,
              .by = c(protein, samplenum, sampletype)) %>%
    # Widen data
    mutate(samplenum = as.integer(as.factor(samplenum))) %>%
    pivot_wider(id_cols = protein, names_from = c(sampletype, samplenum), values_from = cv)
}

# Compute correlations for proteins between sample types
compute_sampletype_corrs <- function(data_in, metadata,
                                     cor_method = "spearman",
                                     cor_use = "pairwise.complete.obs") {
  data_in %>%
    add_metadata(metadata, c("sampletype", "samplenum"), names_to = "protein") %>%
    # For replicates, get mean values
    summarise(value = mean(value, na.rm = TRUE), .by = c(protein, sampletype, samplenum)) %>%
    # Put sample types next to each other
    pivot_wider(id_cols = c(protein, samplenum), names_from = sampletype, values_from = value) %>%
    # Compute correlations per protein
    summarise(corr = cor(Plasma, DBS, use = cor_use, method = cor_method),
              .by = protein)
}

# Compute protein IQRs
compute_iqrs <- function(data_in, metadata) {
  data_in %>%
    add_metadata(metadata, "sampletype", names_to = "protein") %>%
    summarise(iqr = IQR(value, na.rm = TRUE), .by = c(protein, sampletype)) %>%
    pivot_wider(id_cols = protein, names_from = sampletype, values_from = iqr)
}

# Wrapper function to compute the three metrics
compute_qc <- function(data_in, metadata) {
  list(
    "cv" = compute_cvs(data_in, metadata),
    "corr" = compute_sampletype_corrs(remove_repl(data_in, metadata), metadata),
    "iqr" = compute_iqrs(remove_repl(data_in, metadata), metadata)
  )
}

# Compare CVs, correlations, and IQRs between data versions (e.g. raw, normalised, adjusted)
compare_qc <- function(qc_list, fn_suffix = "") {
  # qc_list, list with QC lists from different data versions.
  # If named, the names will be used in the plots as group names
  # fn_suffix, string with a suffix to add to filenames for differentiating between different runs
  
  if (is.null(names(qc_list))) {
    names(qc_list) <- paste0("set", 1:length(qc_list))
  } else {
    names(qc_list) <- make.names(names(qc_list), unique = TRUE)
  }
  
  # mapply to give list element name and x/y labels simultaneously
  qc_plots <- mapply(function(metric, x_label, y_label) {
    plot_out <- lapply(names(qc_list), function(set) {
      # Make long version of each qc df and add set name
      qc_list[[set]][[metric]] %>%
        pivot_longer(cols = -protein) %>%
        mutate(data_set = set)
    }) %>%
      bind_rows() %>%
      # Change order to be the same as in input list
      mutate(data_set = factor(data_set, levels = names(qc_list))) %>%
      filter(!is.na(value)) %>%
      ggplot(aes(x = name, y = value, colour = data_set)) +
      # Make violin plot with boxplot superimposed
      geom_violin(linewidth = .8) +
      # Make thinner and adjust spread within each category to match violins
      geom_boxplot(outliers = FALSE, width = .1, position = position_dodge(width = .9)) +
      scale_colour_brewer(palette = "Set2") +
      labs(x = x_label, y = y_label, colour = "Data set") +
      plot_theme()
    
    # Remove x tick and x axis text for correlation
    if (metric == "corr") {
      plot_out <- plot_out +
        theme(axis.text.x = element_blank(),
              axis.ticks.x = element_blank())
    }
    
    plot_out
  },
  c("cv", "corr", "iqr"),
  c("Sample type + individual", "", "Sample type"),
  c("CV%", "Spearman rho", "IQR"),
  SIMPLIFY = FALSE)
  
  # Correlate CVs and IQRs between versions
  qc_corr_plots <- mapply(function(metric) {
    lapply(names(qc_list), function(set) {
      qc_list[[set]][[metric]] %>%
        pivot_longer(cols = -protein) %>%
        mutate(data_set = set)
    }) %>%
      bind_rows() %>%
      group_by(name) %>% nest() %>%
      mutate(corr_plot = map(data, function(x) {
        x %>% pivot_wider(id_cols = protein, names_from = data_set, values_from = value) %>%
          column_to_rownames("protein") %>%
          # ggpairs seems to order levels by column order
          ggpairs(title = name) +
          plot_theme(12)
        
      })) %>%
      ungroup() %>%
      pull(corr_plot)
    
  }, c("cv", "iqr"), SIMPLIFY = FALSE)
  
  # Save plots
  fn_cv <- make_filename("qc", paste0("cv_comparison", fn_suffix, ".pdf"))
  fn_corr <- make_filename("qc", paste0("corr_comparison", fn_suffix, ".pdf"))
  fn_iqr <- make_filename("qc", paste0("iqr_comparison", fn_suffix, ".pdf"))
  
  ggsave(filename = fn_cv, plot = qc_plots$cv, height = 5, width = 9)
  ggsave(filename = fn_corr, plot = qc_plots$corr, height = 5, width = 6)
  ggsave(filename = fn_iqr, plot = qc_plots$iqr, height = 5, width = 7)
  
  fn_cv_corr <- make_filename("qc", paste0("cv_correlation", fn_suffix, ".pdf"))
  fn_iqr_corr <- make_filename("qc", paste0("iqr_correlation", fn_suffix, ".pdf"))
  
  pdf(file = fn_cv_corr, onefile = TRUE)
  for (i in qc_corr_plots$cv) {
    print(i)
  }
  dev.off()
  
  pdf(file = fn_iqr_corr, onefile = TRUE)
  for (i in qc_corr_plots$iqr) {
    print(i)
  }
  dev.off()
  
  rm(list = setdiff(ls(), c("fn_cv", "fn_corr", "fn_iqr", "fn_cv_corr", "fn_iqr_corr")))
  return(c(fn_cv, fn_corr, fn_iqr, fn_cv_corr, fn_iqr_corr))
}

# Barplot of paired protein correlations between sampletypes
make_paired_corr_barplot <- function(qc_in, metadata, facet_method = TRUE,
                                     col_by = c("detectability", "method"),
                                     add_random_pairs = NULL) {
  # add_random_pairs, if a data df, correlation across sample types for random pairs is calculated and superimposed as a density
  
  plt_dat <- qc_in$corr %>%
    (function(x) {
      if (col_by[1] == "detectability") {
        x <- left_join(x, metadata$prot_info %>%
                         select(protein, contains("detectability"), method),
                       by = "protein") %>%
          mutate(col_var = case_when(detectability_dbs > 75 & detectability_plasma > 75 ~ "Detected",
                                     detectability_dbs > 75 & detectability_plasma < 25 ~ "DBS only",
                                     detectability_plasma > 75 & detectability_dbs < 25 ~ "Plasma only",
                                     TRUE ~ "Low detectability")) %>%
          mutate(col_var = factor(col_var,
                                  levels = c("Low detectability", "Plasma only", "DBS only", "Detected")))
        
      } else {
        x <- left_join(x, metadata$prot_info %>%
                         select(protein, method), by = "protein") %>%
          mutate(col_var = method)
        
      }
      
      return(x)
    })()
  
  # Get correlation for random pairs
  if (is.data.frame(add_random_pairs)) {
    # Calculate for number of pairs present
    # Per method if selected
    if (facet_method) {
      random_cor <- add_random_pairs %>%
        remove_repl(metadata) %>%
        add_metadata(metadata, c(sampletype, samplenum), method) %>%
        filter(name %in% plt_dat$protein) %>%
        group_by(method) %>% nest() %>%
        mutate(cor = map(data, function(d) {
          d_pla <- pivot_wider(d, id_cols = c(samples, sampletype, samplenum))
          d_dbs <- d_pla %>% filter(sampletype == "DBS")
          d_pla <- d_pla %>% filter(sampletype == "Plasma")
          d_dbs <- d_dbs[match(d_pla$samplenum, d_dbs$samplenum), ]
          
          random_cor <- sapply(seq(1, length(unique(d$name))), function(x) {
            p1 = sample(unique(d$name), 1)
            p2 = sample(setdiff(unique(d$name), p1), 1)
            
            tibble(p1, p2, corr = cor(
              select(d_pla, all_of(p1)),
              select(d_dbs, all_of(p2)),
              use = "pairwise.complete.obs",
              method = "spearman"
            ))
          }, simplify = FALSE) %>% bind_rows() %>%
            mutate(method = method)
          
        })) %>%
        pull(cor) %>% bind_rows()
      
    } else {
      d_pla <- add_random_pairs %>%
        remove_repl(metadata) %>%
        add_metadata(metadata, c(sampletype, samplenum), long_out = FALSE)
      d_dbs <- d_pla %>% filter(sampletype == "DBS")
      d_pla <- d_pla %>% filter(sampletype == "Plasma")
      d_dbs <- d_dbs[match(d_pla$samplenum, d_dbs$samplenum), ]
      
      random_cor <- sapply(seq(1, nrow(plt_dat)), function(x) {
        p1 = sample(plt_dat$protein, 1)
        p2 = sample(setdiff(plt_dat$protein, p1), 1)
        
        tibble(p1, p2, corr = cor(
          select(d_pla, all_of(p1)),
          select(d_dbs, all_of(p2)),
          use = "pairwise.complete.obs",
          method = "spearman"
        ))
      }, simplify = FALSE) %>% bind_rows()
      
    }
  }
  
  if (facet_method) {
    plt <- plt_dat %>% group_by(method) %>% nest() %>%
      mutate(p = map(data, function(pd) {
        p <- pd %>%
          mutate(method = method) %>%
          ggplot(aes(x = corr)) +
          geom_histogram(aes(fill = col_var), colour = "black", linewidth = .4,
                         bins = 30) +
          geom_vline(xintercept = 0, linetype = 2, colour = "grey") +
          facet_wrap(~ method) +
          xlim(-1, 1) +
          labs(x = "Paired correlation", y = "Count") +
          theme_classic(14)
        
        md <- method
        
        if (is.data.frame(add_random_pairs)) {
          bin_max <- max(hist(pd$corr, plot = FALSE, breaks = seq(-1, 1, length.out = 30))$counts)
          
          p <- p + geom_density(aes(y = after_stat(scaled) * bin_max),
                                data = filter(random_cor, method == md),
                                linetype = 2)
        }
        
        if (col_by[1] == "detectability") {
          p <- p +
            scale_fill_manual(values = c("DBS only" = "#FB9A99", "Plasma only" = "#A6CEE3",
                                         "Low detectability" = "#D9D9D9", "Detected" = "#1B9E77"),
                              breaks = c("Detected", "DBS only", "Plasma only", "Low detectability")) +
            labs(fill = "Protein\ndetectability")
          
        } else {
          p <- p +
            scale_fill_manual(values = c("PRM" = "#1375bd", "NULISA" = "#26a9e1",
                                         "PEA" = "#13a79f", "DIA" = "#2bb672")) +
            labs(fill = "Platform")
        }
        
        return(p)
      })) %>%
      pull(p) %>%
      wrap_plots(guides = "collect")
    
  } else {
    plt <- ggplot(plt_dat, aes(x = corr)) +
      geom_histogram(aes(fill = col_var), colour = "black", linewidth = .4,
                     bins = 30) +
      geom_vline(xintercept = 0, linetype = 2, colour = "grey") +
      xlim(-1, 1) +
      labs(x = "Paired correlation", y = "Count", fill = "Protein\ndetectability") +
      theme_classic(14)
    
    if (is.data.frame(add_random_pairs)) {
      bin_max <- max(hist(plt_dat$corr, plot = FALSE, breaks = seq(-1, 1, length.out = 30))$counts)
      
      plt <- plt + geom_density(aes(y = after_stat(scaled) * bin_max),
                                data = random_cor, linetype = 2)
    }
    
    if (col_by[1] == "detectability") {
      plt <- plt +
        scale_fill_manual(values = c("DBS only" = "#FB9A99", "Plasma only" = "#A6CEE3",
                                     "Low detectability" = "#D9D9D9", "Detected" = "#1B9E77"),
                          breaks = c("Detected", "DBS only", "Plasma only", "Low detectability")) +
        labs(fill = "Protein\ndetectability")
      
    } else {
      plt <- plt +
        scale_fill_manual(values = c("PRM" = "#1375bd", "NULISA" = "#26a9e1",
                                     "PEA" = "#13a79f", "DIA" = "#2bb672")) +
        labs(fill = "Platform")
    }
  }
  
  return(plt)
}

# Summarise paired correlations
make_paired_corr_summary <- function(qc_in, metadata) {
  qc_in$corr %>%
    left_join(metadata$prot_info %>%
                select(protein, method, contains("detectability")), by = "protein") %>%
    mutate(det_cat = case_when(detectability_dbs >= 75 & detectability_plasma >= 75 ~ "Detected",
                               detectability_dbs >= 75 & detectability_plasma <= 75 ~ "DBS only",
                               detectability_dbs <= 75 & detectability_plasma >= 75 ~ "Plasma only",
                               TRUE ~ "Low")) %>% filter(!is.na(corr)) %>%
    summarise(n = n(),
              min = min(corr), mean = mean(corr),
              median = median(corr), max = max(corr),
              .by = c(method, det_cat)) %>%
    mutate(det_cat = factor(det_cat, levels = c("Detected", "DBS only", "Plasma only", "Low"))) %>%
    arrange(method, det_cat)
}

# CV% per method and sample type and individual
make_cv_barplot <- function(qc_list, metadata, only_complete = TRUE) {
  # Categorise CV values into bins
  cv_cat <- qc_list$cv %>% mutate(across(where(is.numeric), function(x) {
    case_when(x < 10 ~ "<10",
              x > 50 ~ ">50",
              x > 30 ~ "30-50",
              x < 30 ~ "10-30")
  })) %>%
    (function(x) {
      if (only_complete) filter(x, complete.cases(x))
      else x
    })() %>%
    pivot_longer(-protein) %>%
    filter(!is.na(value)) %>%
    left_join(metadata$prot_info %>% select(protein, method), by = "protein") %>%
    mutate(value = factor(value, levels = c(">50", "30-50", "10-30", "<10"))) %>%
    count(name, value, method) %>%
    # Facet by individual and sampletype
    separate_wider_delim(name, delim = "_", names = c("sampletype", "individual")) %>%
    mutate(individual = paste0("QC sample  ", individual)) %>%
    mutate(percent = n / sum(n) * 100, .by = c(sampletype, individual, method))
  
  # Count proteins per method
  n_prot <- cv_cat %>% summarise(n = sum(n), .by = c(sampletype, individual, method)) %>%
    distinct(method, sampletype, individual, n) %>% mutate(lbl = paste0(method, "\nN = ", n)) %>%
    arrange(method) %>% select(-n)
  # Order x labels by extracting all relevant names in turn
  lbl_order <- c(str_subset(n_prot$lbl, "^DIA"), str_subset(n_prot$lbl, "^PEA"),
                 str_subset(n_prot$lbl, "^NULISA"), str_subset(n_prot$lbl, "^PRM"))
  
  cv_plt <- cv_cat %>%
    left_join(n_prot, by = c("method", "sampletype", "individual")) %>%
    # Reorder x labels
    mutate(lbl = factor(lbl, levels = unique(lbl_order))) %>%
    ggplot(aes(x = lbl, y = percent, fill = value)) +
    geom_col() +
    labs(x = "Method", y = "Percent of assays [%]", fill = "CV range [%]") +
    scale_fill_brewer(palette = "RdBu", direction = 1) +
    plot_theme(12, theme_classic()) +
    theme(strip.text = element_text(size = 14))
  
  # Facet in different ways
  if (!only_complete) {
    cv_plt <- cv_plt + facet_grid2(rows = vars(individual), cols = vars(sampletype),
                                   scales = "free", independent = "all")
  } else {
    cv_plt <- cv_plt + facet_grid2(rows = vars(individual), cols = vars(sampletype))
  }
  
  return(cv_plt)
}

# CV% per sampletype (and method if wanted)
make_cv_barplot2 <- function(qc_list, legend_pos = "top", per_method = FALSE, metadata) {
  # Categorise CV values into bins
  cv_cat <- qc_list$cv %>%
    summarise(Plasma = mean(c(Plasma_1, Plasma_2), na.rm = FALSE),
              DBS = mean(c(DBS_1, DBS_2), na.rm = FALSE),
              .by = protein) %>%
    mutate(across(where(is.numeric), function(x) {
      case_when(x < 10 ~ "<10",
                x > 50 ~ ">50",
                x > 30 ~ "30-50",
                x < 30 ~ "10-30")
    })) %>%
    pivot_longer(-protein) %>%
    # Only complete proteins!
    filter(sum(!is.na(value)) == 2, .by = protein) %>%
    mutate(value = factor(value, levels = c(">50", "30-50", "10-30", "<10")))
  
  # Define grouping variables depending on if it should be by method
  if (per_method) {
    grp_vec <- c("name", "method")
    
    cv_cat <- left_join(cv_cat, metadata$prot_info %>% select(protein, method), by = "protein") %>%
      mutate(method = factor(method, levels = c("DIA", "PEA", "NULISA", "PRM")))
    
  } else {
    grp_vec <- "name"
  }
  
  # Count groups
  cv_cat <- count(cv_cat, across(all_of(c("value", grp_vec)))) %>%
    mutate(percent = n / sum(n) * 100, .by = all_of(grp_vec))
  
  
  cv_plt <- if (per_method) {
    ggplot(cv_cat, aes(x = method, y = percent, fill = value)) +
      geom_col() +
      facet_grid2(rows = vars(name))
    
  } else {
    ggplot(cv_cat, aes(x = name, y = percent, fill = value)) +
      geom_col()
  }
  
  cv_plt <- cv_plt +
    labs(x = NULL, y = "Percent of assays [%]", fill = "CV range [%]") +
    scale_fill_brewer(palette = "RdBu", direction = 1,
                      breaks = c("<10", "10-30", "30-50", ">50")) +
    plot_theme(12, theme_classic()) +
    # Adjust distances from bars to axes
    scale_y_continuous(expand = expansion(mult = c(0, .05))) +
    theme(strip.text = element_text(size = 16),
          strip.background = element_blank(),
          axis.line.x = element_blank(),
          axis.ticks.x = element_blank(),
          legend.position = legend_pos)
  
  return(cv_plt)
}

# Make a summary table over protein numbers relating to CVs
make_cv_summary_table <- function(qc_raw, qc_pqn, metadata) {
  lapply(c("All", ">75% detectability"), function(set) {
    # Get CVs and add gene names
    qc <- switch(set, "All" = qc_raw, ">75% detectability" = qc_pqn) %>%
      pluck("cv") %>%
      left_join(metadata$prot_info %>% select(protein, gene), by = "protein")
    
    # Count assays and proteins in whole set, specific to sample-type, and in both
    tibble(
      Subset = c(set, "   with CV (DBS)", "   with CV (Plasma)", "   with CV (both)"),
      `N assays` = c(
        nrow(qc),
        qc %>% select(protein, contains("DBS")) %>% filter(complete.cases(.)) %>% nrow(),
        qc %>% select(protein, contains("Plasma")) %>% filter(complete.cases(.)) %>% nrow(),
        qc %>% filter(complete.cases(.)) %>% nrow()
      ),
      `N proteins` = c(
        qc %>% distinct(gene) %>% nrow(),
        qc %>% select(protein, contains("DBS"), gene) %>% filter(complete.cases(.)) %>% distinct(gene) %>% nrow(),
        qc %>% select(protein, contains("Plasma"), gene) %>% filter(complete.cases(.)) %>% distinct(gene) %>% nrow(),
        qc %>% filter(complete.cases(.)) %>% distinct(gene) %>% nrow()
      )
    ) %>%
      mutate(`Percent of assays` = round(`N assays` / nrow(qc) * 100, digits = 1),
             `Percent of proteins` = round(`N proteins` / (qc %>% distinct(gene) %>% nrow()) * 100, digits = 1))
  }) %>%
    bind_rows() %>%
    relocate(Subset, `N assays`, `Percent of assays`)
}

# Make a detectability table and plot for proteins
make_det_table <- function(metadata) {
  # Categorise proteins into detected, sample-specific, or not detected
  metadata$prot_info %>%
    select(protein, contains("detect"), method) %>%
    rename(dbs = detectability_dbs, plasma = detectability_plasma) %>%
    mutate(det_cat = case_when(dbs > 75 & plasma > 75 ~ "Detected",
                               dbs > 75 & plasma < 25 ~ "DBS only",
                               dbs < 25 & plasma > 75 ~ "Plasma only",
                               TRUE ~ "Low detectability")) %>%
    count(method, det_cat) %>%
    mutate(percent = n / sum(n) * 100, .by = method) %>%
    # Order categories for plot
    mutate(det_cat = factor(det_cat, levels = rev(c("Detected", "DBS only",
                                                    "Plasma only", "Low detectability")))) %>%
    arrange(method, desc(det_cat))
}

# Calculate detectabilities of each sample, per method and in total
# Input is the data_list target (list containing raw data, metadata, and LODs)
calc_samp_det <- function(data_list) {
  # Different methods use different ways to calculuate detectability!
  # DIA/PRM: count NAs, PEA/NULISA: conc > LOD, NULISA absolute quant: conc within LOQ
  
  # Long format data
  d <- data_list$data %>% add_metadata(data_list$metadata, sampletype, c(method, unit),
                                       names_to = "protein")
  
  # DIA/PRM
  ms_det <- d %>% filter(method %in% c("DIA", "PRM")) %>%
    summarise(n = sum(!is.na(value)), percent = n / n() * 100,
              .by = c(samples, sampletype, method))
  
  # PEA/NULISA (affinity methods)
  aff_det <- d %>% filter(unit %in% c("NPX", "NPQ")) %>%
    # Add LODs
    left_join(data_list$pea_lod, by = "protein") %>%
    left_join(data_list$nulisa_lod %>% select(protein, sampletype, lod_nul = lod),
              by = c("protein", "sampletype")) %>%
    # Merge into one column
    mutate(lod = case_when(is.na(lod) ~ lod_nul, TRUE ~ lod)) %>%
    select(-lod_nul) %>%
    summarise(n = sum(value >= lod, na.rm = TRUE), percent = n / n() * 100,
              .by = c(samples, sampletype, method))
  # (sum the nulisa numbers with the absquant nulisa numbers below)
  
  # NULISA absolute quantification
  nul_aq_det <- d %>% filter(unit == "pg/mL") %>%
    left_join(data_list$nulisa_lod %>% select(protein, sampletype, lod, lloq, uloq),
              by = c("protein", "sampletype")) %>%
    # Convert values from log2 scale
    mutate(value = 2**value) %>%
    # If LOD is missing, use ULOQ
    mutate(lod = case_when(is.na(lod) ~ lloq, TRUE ~ lod)) %>%
    select(-lloq) %>%
    summarise(n = sum(value >= lod & value <= uloq, na.rm = TRUE),
              percent = n / n() * 100,
              .by = c(samples, sampletype))
  
  # Combine NULISA values and separate out PEA
  nul_tot <- data_list$metadata$prot_info %>% filter(method == "NULISA") %>% nrow()
  nul_det <- aff_det %>%
    filter(method == "NULISA") %>%
    bind_rows(nul_aq_det) %>%
    summarise(n = sum(n), .by = c(samples, sampletype)) %>%
    mutate(method = "NULISA", percent = n / nul_tot * 100)
  
  pea_det <- aff_det %>% filter(method == "PEA")
  
  det_out <- bind_rows(ms_det, pea_det, nul_det) %>%
    pivot_wider(id_cols = c(samples, sampletype), names_from = method, values_from = c(n, percent))
  
  return(det_out)
}

make_det_plot <- function(det_table) {
  tbl <- det_table %>%
    mutate(method = factor(method, levels = c("DIA", "PEA", "NULISA", "PRM"))) %>%
    # Add protein numbers to names
    mutate(lbl = paste0(method, "\nN = ", sum(n)), .by = method)
  
  # Labels for x axis ticks
  x_lbl <- tbl %>% arrange(method) %>% distinct(method, lbl)
  
  det_lab <- tbl %>%
    # Make text for labelling bars
    mutate(lab = n, #paste0(n, " (", signif(percent, 2), "%)"),
           y = cumsum(percent) - percent + percent / 2,
           .by = method) %>%
    select(method, lab, y)
  
  # Also labels to put above bars showing the total number of detected assays (any sample type)
  tot_det_lab <- det_table %>%
    mutate(det_cat = case_when(det_cat == "Low detectability" ~ "low", TRUE ~ "det")) %>%
    summarise(n = sum(n), .by = c(method, det_cat)) %>%
    mutate(percent = n / sum(n) * 100, .by = method) %>%
    filter(det_cat == "det") %>%
    mutate(lab = paste0(n, " (", signif(percent, 2), "%)"),
           y = 105) %>%
    select(method, lab, y)
  # Skip for now
  # det_lab <- bind_rows(det_lab, tot_det_lab)
  
  det_plt <- tbl %>%
    ggplot() +
    geom_col(aes(x = method, y = percent, fill = det_cat)) +
    geom_text(aes(x = method, y = y, label = lab), data = det_lab) +
    scale_fill_manual(values = c("DBS only" = "#FB9A99", "Plasma only" = "#A6CEE3",
                                 "Low detectability" = "#D9D9D9", "Detected" = "#1B9E77")) +
    labs(x = NULL, y = "Percent of assays [%]", fill = NULL) +
    scale_x_discrete(breaks = x_lbl$method, labels = x_lbl$lbl) +
    # Remove space between bars and bottom of y-axis
    scale_y_continuous(expand = expansion(add = c(0, 5))) +
    plot_theme(text_size = 12, base_theme = theme_classic())
  
  return(det_plt)
}
# Or histograms
make_det_histogram <- function(metadata) {
  metadata$prot_info %>%
    select(protein, method, contains("detectability")) %>%
    pivot_longer(-c(protein, method), names_to = "sampletype", values_to = "detectability") %>%
    mutate(sampletype = str_remove(sampletype, "detectability_")) %>%
    mutate(sampletype = case_when(sampletype == "dbs" ~ "DBS",
                                  sampletype == "plasma" ~ "Plasma")) %>%
    # Scale densities to go to 1 for better visibility
    ggplot(aes(x = detectability, fill = method)) +
    geom_histogram(colour = "grey30", bins = 10) +
    facet_grid2(rows = vars(sampletype), axes = "all", remove_labels = "x", ) +
    scale_fill_manual(values = c("PRM" = "#1375BD", "NULISA" = "#26A9E1",
                                 "PEA" = "#13A79F", "DIA" = "#2BB672"),
                      breaks = c("DIA", "PEA", "NULISA", "PRM")) +
    labs(x = "Detectability [%]", y = "Number of assays", fill = NULL) +
    plot_theme(12, theme_classic()) +
    theme(panel.grid.major.x = element_line(colour = "grey75", linetype = 3),
          strip.text = element_text(size = 14),
          strip.background = element_blank(),
          legend.position = "top")
}
# or an upset plot of detectability categories
make_det_upset_plot <- function(metadata, by_method = FALSE) {
  plt_dat <- metadata$prot_info %>%
    select(protein, gene, contains("detect"), method) %>%
    rename(dbs = detectability_dbs, plasma = detectability_plasma) %>%
    mutate(det_cat = case_when(dbs >= 75 & plasma >= 75 ~ "Both",
                               dbs >= 75 & plasma <= 25 ~ "DBS",
                               dbs <= 25 & plasma >= 75 ~ "Plasma",
                               TRUE ~ "None"))
  
  # Functions for helping plotting
  upset_dat_helper <- function(x) {
    x %>%
      # Per gene to see if one protein is categorised in multiple ways
      distinct(gene, det_cat) %>%
      mutate(value = TRUE) %>%
      pivot_wider(id_cols = gene, names_from = det_cat, values_from = value) %>%
      replace(is.na(.), FALSE)
  }
  upset_plt_helper <- function(x) {
    upset(x, intersect = colnames(x)[-1],
          base_annotations = list(
            "Intersection size" = intersection_size(
              text = list(size = 2.5)
            )
          ),
          stripes = alpha("white", 0),
          queries = list(
            upset_query(set = "Both", fill = "#1B9E77"),
            upset_query(set = "DBS", fill = "#FB9A99"),
            upset_query(set = "Plasma", fill = "#A6CEE3"),
            upset_query(set = "None", fill = "#D9D9D9")
          ), wrap = TRUE, name = "")
  }
  
  if (by_method) {
    plt <- plt_dat %>%
      mutate(method = factor(method, levels = c("DIA", "PEA", "NULISA", "PRM"))) %>%
      group_by(method) %>% nest() %>%
      mutate(plt = map(data, function(x) {
        plt_dat <- upset_dat_helper(x)
        
        upset_plt_helper(plt_dat) +
          ggtitle(method) +
          theme(plot.title = element_text(hjust = .45))
        
      })) %>%
      pull(plt)
    
  } else {
    plt_dat <- upset_dat_helper(plt_dat)
    plt <- upset_plt_helper(plt_dat)
  }
  
  return(plt)
}

# Make boxplots of samples
make_sample_boxplots <- function(data_in, metadata) {
  # data_in, either a data frame with protein measurements or
  # a named list where each element is a data frame with protein measurements,
  # in which case a faceted plot is made
  
  if (!is.data.frame(data_in) && is.list(data_in)) {
    plot_data <- lapply(names(data_in), function(nm) {
      # Add the name of the data into the data frame
      data_in[[nm]] %>%
        pivot_longer(-samples) %>%
        mutate(data_name = nm)
    }) %>%
      # Bind together and add sample type and method information
      bind_rows() %>%
      # Set order of data sets to be the same as in the input list
      mutate(data_name = factor(data_name, levels = names(data_in))) %>%
      add_metadata(metadata, "sampletype", "method", long_in = TRUE)
    
  } else {
    plot_data <- 
      data_in %>%
      add_metadata(metadata, "sampletype", "method")
  }
  
  plot <- ggplot(plot_data, aes(x = samples, y = value, colour = sampletype)) +
    geom_boxplot() +
    scale_colour_brewer(palette = "Pastel1") +
    labs(x = "Sample", y = "Value", colour = "Sample\ntype") +
    theme_classic() +
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())
  
  # Facet by method and (if multiple datasets provided) data name
  if (!is.data.frame(data_in) && is.list(data_in)) {
    plot <- plot + facet_grid2(cols = vars(method), rows = vars(data_name),
                               scales = "free", independent = "y", axes = "all")
    
  } else {
    plot <- plot + facet_grid2(cols = vars(method), scales = "free", independent = "y")
  }
  
  return(plot)
}

# Run PCA
run_pca <- function(data_in, metadata, scale = TRUE, center = TRUE) {
  # Use only proteins fully detected in both sample types
  data_in %>% filter_det(metadata, 100, 100) %>%
    column_to_rownames("samples") %>%
    prcomp(scale. = scale, center = center)
}

# Plot PCA
plot_pca <- function(x_in, pcs = c(1, 2), col_vec = NULL,
                     col_scale = NULL, fill_scale = NULL,
                     biplot = FALSE, biplot_ellipse = TRUE) {
  
  # Use `summary()` to get proportion of variance for PCs unless biplot
  # (does not accept summary.prcomp objects)
  pca <- if (biplot & length(pcs) == 2) x_in else summary(x_in)
  
  if (biplot & length(pcs) == 2) {
    # Make axis names with proportions of variance
    axis_names <- summary(pca) %>%
      pluck("importance") %>%
      as.data.frame() %>%
      slice(2) %>%
      select(all_of(pcs)) %>%
      unlist() %>%
      signif(2)
    axis_names <- paste0("PC", pcs, " (", axis_names * 100, "%)")
    
    plt_out <- ggbiplot(pca, choices = pcs, groups = col_vec, ellipse = biplot_ellipse, varname.size = 5) +
      col_scale + fill_scale +
      labs(x = axis_names[1], y = axis_names[2], colour = "Group", fill = "Group") +
      plot_theme(base_theme = theme_classic()) +
      theme(aspect.ratio = 1)
    
  } else if (biplot & length(pcs) != 2) {
    stop("The biplot needs exactly two PCs.")
    
  } else {
    # Make data frame for plotting, unless making a biplot
    plt_dat <- pca %>%
      pluck("x") %>%
      as.data.frame() %>%
      select(all_of(pcs)) %>%
      # Add importance to names
      rename_with(\(x) {
        paste0(x, " (", signif(pca$importance[2, pcs], 2) * 100, "%)")
      }) %>%
      (\(x) {if (!is.null(col_vec)) {
        mutate(x, colr = col_vec)
      } else {x}})()
    
    # Get the names (used if 2 PCs) and indices (used if more PCs) of the columns to plot
    cols_to_plot <- str_subset(colnames(plt_dat), paste(paste0("^PC", pcs), collapse = "|"))
    inds_to_plot <- str_which(colnames(plt_dat), paste(paste0("^PC", pcs), collapse = "|"))
    
    # Make plot
    if (length(pcs) == 2) {
      # Two PCs
      plt_out <- ggplot(plt_dat, aes(x = .data[[cols_to_plot[1]]], y = .data[[cols_to_plot[2]]],
                                     colour = if (!is.null(col_vec)) {colr} else {NULL})) +
        geom_point(size = 2.5, alpha = 0.8) +
        col_scale +
        labs(colour = "Group") +
        plot_theme(base_theme = theme_classic())
      
    } else if (length(pcs) > 2) {
      # Pairs plot if more than two PCs
      plt_out <- ggpairs(plt_dat, mapping = aes(colour = if (!is.null(col_vec)) {colr} else {NULL}),
                         columns = inds_to_plot,
                         lower = list(continuous = wrap("points", alpha = 0.5)),
                         diag = list(continuous = wrap("densityDiag", alpha = 0.5))) +
        plot_theme(base_theme = theme_classic()) +
        theme(strip.background = element_rect(fill = "white"),
              panel.grid = element_blank())
      
      if (!is.null(col_scale)) {plt_out <- plt_out + col_scale + labs(colour = "Group")}
      if (!is.null(fill_scale)) {plt_out <- plt_out + fill_scale + labs(fill = "Group")}
      
    } else {
      stop("Select at least two PCs to plot.")
    }
  }
  
  return(plt_out)
}

# PCA per sampletype
plot_pca_per_sampletype <- function(data_in, metadata, scale = TRUE, center = TRUE) {
  data_in %>%
    remove_repl(metadata) %>%
    add_metadata(metadata, sampletype) %>%
    group_by(sampletype) %>% nest() %>%
    mutate(plt = map(data, function(x) {
      pivot_wider(x, id_cols = samples, names_from = name, values_from = value) %>%
        run_pca(metadata, scale = scale, center = center) %>%
        plot_pca() +
        labs(title = sampletype) +
        theme(plot.title = element_text(size = 16))
    })) %>%
    ungroup() %>%
    pull(plt)
}

# Combined PCA plot of both all and per sampletype
plot_pca_combined <- function(data_in, metadata, scale = TRUE, center = TRUE) {
  
  # PCA with all samples
  pca_all <- run_pca(data_in, metadata, scale = scale, center = center)
  col_all <- metadata$samp_info[match(rownames(pca_all$x), metadata$samp_info$samples),
                                "sampletype", drop = TRUE]
  pca_all <- plot_pca(pca_all, col_vec = col_all,
                      col_scale = scale_colour_manual(values = c("DBS" = "#FB9A99", "Plasma" = "#A6CEE3"))) +
    labs(colour = "Sample type")
  
  # PCA per sample type
  pca_st <- plot_pca_per_sampletype(data_in, metadata, scale = scale, center = center)
  
  return(list(pca_all = pca_all, pca_sampletype = pca_st))
}

# Helper function for making the next table
get_average_range <- function(x, avg_fun = median, digits = 1, na.rm = TRUE) {
  paste0(as.character(round(avg_fun(x, na.rm = na.rm), digits)),
         " (", as.character(round(min(x, na.rm = na.rm), digits)),
         ", ", as.character(round(max(x, na.rm = na.rm), digits)),
         ")")
}

# Overall method comparison table
make_method_table <- function(qc_in, metadata) {
  tbl <- metadata$prot_info %>%
    select(protein, method, gene, contains("detectability")) %>%
    # Add IQRs and CVs
    left_join(qc_in$iqr %>% rename(iqr_DBS = DBS, iqr_Plasma = Plasma), by = "protein") %>%
    left_join(qc_in$cv %>% rename_with(function(x) {
      c(x[1], paste0("cv_", x[-1]))
    }), by = "protein") %>%
    mutate(med_cv_dbs = median(c(cv_DBS_1, cv_DBS_2), na.rm = TRUE),
           med_cv_plasma = median(c(cv_Plasma_1, cv_Plasma_2), na.rm = TRUE),
           .by = protein) %>%
    mutate(method = factor(method, levels = c("DIA", "PEA", "NULISA", "PRM"))) %>%
    arrange(method) %>%
    summarise(n = n(),
              prot = length(unique(gene)),
              n_det = sum(detectability_dbs >= 75 & detectability_plasma >= 75),
              n_dbs = sum(detectability_dbs >= 75 & detectability_plasma <= 25),
              n_pla = sum(detectability_dbs <= 25 & detectability_plasma >= 75),
              "N assays (%) detected, Both" = paste0(n_det, " (", round(n_det / n * 100, 1), ")"),
              "N assays (%) detected, DBS" = paste0(n_dbs, " (", round(n_dbs / n * 100, 1), ")"),
              "N assays (%) detected, Plasma" = paste0(n_pla, " (", round(n_pla / n * 100, 1), ")"),
              prot_det = length(unique(gene[detectability_dbs >= 75 & detectability_plasma >= 75])),
              prot_dbs = length(unique(gene[detectability_dbs >= 75 & detectability_plasma <= 25])),
              prot_pla = length(unique(gene[detectability_dbs <= 25 & detectability_plasma >= 75])),
              "N proteins (%) detected, Both" = paste0(prot_det, " (", round(prot_det / prot * 100, 1), ")"),
              "N proteins (%) detected, DBS" = paste0(prot_dbs, " (", round(prot_dbs / prot * 100, 1), ")"),
              "N proteins (%) detected, Plasma" = paste0(prot_pla, " (", round(prot_pla / prot * 100, 1), ")"),
              "Mean detectability (range) [%], DBS" = get_average_range(detectability_dbs, mean),
              "Mean detectability (range) [%], Plasma" = get_average_range(detectability_plasma, mean),
              "Median CV (range) [%], DBS" = get_average_range(med_cv_dbs),
              "Median CV (range) [%], Plasma" = get_average_range(med_cv_plasma),
              "Median IQR (range), DBS" = get_average_range(iqr_DBS),
              "Median IQR (range), Plasma" = get_average_range(iqr_Plasma),
              .by = method) %>%
    rename(`Assays,  ` = n,
           `Proteins, ` = prot) %>%
    select(-starts_with("n", ignore.case = FALSE),
           -starts_with("prot", ignore.case = FALSE)) %>%
    # Transpose to not be as wide
    t()
  
  colnames(tbl) <- tbl[1, , drop = TRUE]
  tbl <- tbl[-1, ]
  
  return(tbl)
}

# Save excel file of the table with merged cells and some extra formatting
save_method_table <- function(tbl, filename) {
  # Create a workbook stepwise with openxlsx
  wb <- createWorkbook()
  addWorksheet(wb, "Sheet 1")
  
  # Format the input data for merging cells
  tbl2 <- tbl %>%
    as.data.frame() %>%
    rownames_to_column("rowname") %>%
    separate_wider_delim(cols = rowname,
                         delim = ", ",
                         names = c("col1", "Sample type"))
  tbl2 <- rbind(c(NA, colnames(tbl2)[-1]), tbl2)
  
  writeData(wb, sheet = 1, x = tbl2, colNames = FALSE)
  # Cell styling
  mergeCells(wb, 1, 1, 4:6)
  mergeCells(wb, 1, 1, 7:9)
  mergeCells(wb, 1, 1, 10:11)
  mergeCells(wb, 1, 1, 12:13)
  mergeCells(wb, 1, 1, 14:15)
  addStyle(wb, 1, style = createStyle(valign = "center"),
           rows = 4:15, cols = 1)
  addStyle(wb, 1, style = createStyle(textDecoration = "bold"),
           rows = 1, cols = 1:ncol(tbl2))
  addStyle(wb, 1, style = createStyle(textDecoration = "bold"),
           rows = 1:nrow(tbl2), cols = 1)
  setColWidths(wb, 1, 1:ncol(tbl2), widths = "auto")
  
  saveWorkbook(wb, filename, overwrite = TRUE)
  filename
}

# Protein composition comparison of methods
make_method_upset <- function(metadata) {
  metadata$prot_info %>%
    select(gene, method) %>%
    distinct() %>%
    mutate(value = TRUE) %>%
    pivot_wider(id_cols = gene, names_from = method,
                values_from = value) %>%
    mutate(across(where(is.logical), function(x) case_when(is.na(x) ~ FALSE, TRUE ~ x))) %>%
    upset(intersect = c("PEA", "DIA", "PRM", "NULISA"),
          base_annotations = list(
            "Intersection size" = intersection_size(
              text = list(size = 2.5)
            )
          ), name = "") &
    theme(axis.text = element_text(colour = 1))
}

# Global sample-sample correlation per method
calc_samp_cor <- function(data_in, metadata) {
  cor_method <- data_in %>% remove_repl(metadata) %>%
    add_metadata(metadata, c(sampletype, samplenum), method) %>%
    group_by(method) %>% nest() %>%
    mutate(d = map(data, function(x) {
      # Compute correlations
      corr <- x %>% arrange(sampletype, samplenum) %>%
        pivot_wider(id_cols = name, names_from = samples, values_from = value) %>%
        column_to_rownames("name") %>%
        cor(method = "spearman", use = "pairwise.complete.obs")
      
      # Remove redundant values (and the diagonal)
      corr[upper.tri(corr, diag = TRUE)] <- NA
      corr %>%
        as.data.frame() %>%
        rownames_to_column("samp1") %>%
        pivot_longer(-samp1, names_to = "samp2", values_to = "corr") %>%
        filter(!is.na(corr))
      
    })) %>% select(-data) %>%
    unnest(d) %>% ungroup() %>%
    mutate(same_individual = str_extract(samp1, "\\d+") == str_extract(samp2, "\\d+"),
           sampletype1 = str_extract(samp1, "Plasma|DBS"),
           sampletype2 = str_extract(samp2, "Plasma|DBS"))
  
}
plot_samp_cor <- function(samp_cor) {
  samp_cor %>%
    # Plot by method and correlation type (dbs vs dbs, plasma vs plasma, dbs vs plasma)
    mutate(tp = case_when(sampletype1 == "Plasma" & sampletype2 == "Plasma" ~ "Plasma-Plasma",
                          sampletype1 == "DBS" & sampletype2 == "DBS" ~ "DBS-DBS",
                          same_individual ~ "Same individual",
                          TRUE ~ "DBS-Plasma")) %>%
    ggplot(aes(x = corr, colour = tp)) +
    geom_density(linewidth = .75) +
    facet_wrap(~ method, scales = "free_y", axes = "all_x") +
    scale_colour_manual(values = c("DBS-DBS" = "#FB9A99",
                                   "Plasma-Plasma" = "#A6CEE3",
                                   "DBS-Plasma" = "#1B9E77",
                                   "Same individual" = "#FFD92F"),
                        breaks = c("DBS-DBS", "Plasma-Plasma", "Same individual", "DBS-Plasma")) +
    labs(x = "Spearman correlation", y = "Density", colour = NULL) +
    plot_theme(12, theme_classic()) +
    theme(strip.text = element_text(size = 12))
  
}