### Miscellaneous functions and plots

# Detected concentrations of assays with absolute measurements
# With code from Annika
make_conc_table <- function(data_raw, metadata) {
  data_raw %>%
    add_metadata(metadata, sampletype,
                 c(gene, uniprot, unit, contains("detectability"))) %>%
    filter(unit %in% c("pmol_ul", "pg/mL")) %>%
    # Convert values from log2 scale and apply normalisation factor to DBS
    mutate(value = case_when(sampletype == "Plasma" ~ 2**value,
                             sampletype == "DBS" ~ (2**value)*8)) %>%
    mutate( method = case_when( grepl("_PRM", name) ~ "PRM",
                                grepl("_NULISA_AQ", name) ~ "NULISA_AQ"),
            subject = str_extract(samples, "\\d+")) |>
    mutate(Gene_extended = case_when(
      method == "PRM"       ~ str_remove(name, "_PRM$"),
      method == "NULISA_AQ" ~ str_remove(name, "_NULISA_AQ$"),
      TRUE                  ~ name
    )) |>
    group_by(
      gene, 
      Gene_extended, 
      uniprot, 
      sampletype, 
      method, 
      unit, 
      detectability_dbs, 
      detectability_plasma
    ) %>%
    summarize(
      mean_conc   = mean(value, na.rm = TRUE),
      median_conc = median(value, na.rm = TRUE),
      min_conc    = min(value, na.rm = TRUE),
      max_conc    = max(value, na.rm = TRUE),
      sd_conc     = sd(value, na.rm = TRUE),
      .groups = "drop"
    ) |>
    arrange(gene, Gene_extended) |>
    group_by(gene, method) |>
    mutate(
      peptide_num = match(Gene_extended, unique(Gene_extended))
    ) |>
    ungroup() |>
    mutate(Gene_extended_short = case_when(
      method == "PRM" ~ paste0(gene, "_pept", peptide_num),
      TRUE            ~ Gene_extended
    )) |>
    relocate(Gene_extended_short, .after = Gene_extended) |>
    select(-peptide_num) |>
    mutate(detectability = case_when(sampletype == "Plasma" ~ detectability_plasma,
                                     sampletype == "DBS" ~ detectability_dbs)) |>
    select(- c("detectability_dbs", "detectability_plasma")) %>%
    mutate(across(where(is.numeric), function(x) {
      case_when(is.na(x) | is.nan(x) | is.infinite(x) ~ NA, TRUE ~ x)
    }))
}

# Plot median concentrations from DIA per sampletype
plot_median_intensity_dia <- function(data_raw, metadata) {
  plt_dat <- data_raw %>%
    add_metadata(metadata, sampletype, method) %>%
    filter(method == "DIA") %>%
    summarise(value = median(value, na.rm = TRUE),
              .by = c(name, sampletype)) %>%
    mutate(rank = rank(-value), .by = sampletype) %>%
    filter(!is.na(value))
  
  ggplot(plt_dat, aes(x = rank, y = value, colour = sampletype)) +
    geom_point(show.legend = FALSE) +
    geom_text(data = data.frame(rank = c(1500, 2400),
                                value = c(3, 7.5),
                                sampletype = c("Plasma", "DBS")),
              mapping = aes(label = sampletype),
              size = 5, show.legend = FALSE) +
    scale_colour_manual(values = c("DBS" = "#FB9A99", "Plasma" = "#a6cee3")) +
    # Set the same limits as blood_conc2 plot
    ylim(2, 25) +
    labs(x = "Intensity rank", y = "Median DIA intensity (log2)") +
    plot_theme(12, theme_classic()) +
    theme(panel.grid.major.y = element_line(colour = "grey90"))
}

# Plot protein median values of DIA data in the different sample types
make_prot_median_plot <- function(data_in, metadata) {
  plt_data <- data_in %>%
    left_join(metadata$samp_info %>%
                select(samples, sampletype), by = "samples") %>%
    pivot_longer(-c(samples, sampletype)) %>%
    left_join(metadata$prot_info %>%
                select(protein, method, uniprot, gene, contains("detectability")),
              by = c("name" = "protein")) %>%
    filter(method == "DIA") %>%
    summarise(value = median(value, na.rm = TRUE),
              .by = c(name, uniprot, gene, sampletype, contains("detectability"))) %>%
    pivot_wider(id_cols = c(name, uniprot, gene, contains("detectability")),
                names_from = sampletype, values_from = value) %>%
    filter(!is.na(DBS) & !is.na(Plasma))
  
  ggplot(plt_data, aes(x = Plasma, y = DBS)) +
    geom_point(shape = 19, colour = "black", alpha = 0.7) +
    geom_abline(slope = 1, linetype = 2, colour = "red") +
    annotate("text", 20, 5, label = paste0("N: ", nrow(plt_data))) +
    xlim(1, 25.5) + ylim(1, 25.5) +
    plot_theme(13, theme_classic())
}

# Run linear regression to find associations between protein levels and sample types
run_linreg <- function(data_in, metadata,
                       predictor = "sampletype",
                       covariates = NULL,
                       stratify_by = NULL,
                       p_adj_method = "none") {
  # Make formula for linreg
  lr_formula <- paste0("value ~ ", predictor)
  if (!is.null(covariates)) {
    lr_formula <- paste0(lr_formula, " + ", paste(covariates, collapse = " + "))
  }
  lr_formula <- as.formula(lr_formula)
  
  data_in %>%
    add_metadata(metadata, c("samples", all_of(predictor),
                             all_of(covariates), all_of(stratify_by))) %>%
    group_by(across(all_of(c("name", stratify_by)))) %>% nest() %>%
    mutate(linreg_res = map(data, function(x) {
      summary(lm(lr_formula, data = x))$coefficients
    })) %>%
    mutate(median_diff = map(data, function(x) {
      # Only do if have binary variable
      if (length(unique(x[[predictor]])) == 2) {
        lvls <- unique(x[[predictor]])
        
        med_diff <- median(x %>% filter(get(predictor) == lvls[2]) %>% pull(value), na.rm = TRUE) -
          median(x %>% filter(get(predictor) == lvls[1]) %>% pull(value), na.rm = TRUE)
        return(med_diff)
        
      } else {
        return(NA)
      }
      
    })) %>%
    mutate(est = map(linreg_res, function(x) x[2, 1]),
           p = map(linreg_res, function(x) x[2, 4])) %>%
    select(-data, -linreg_res) %>%
    unnest(c(p, est, median_diff)) %>%
    ungroup() %>%
    mutate(adj_p = p.adjust(p, method = p_adj_method), .by = !!stratify_by)
}

# Make volcano plot from p-values
make_volcano_plot <- function(p, x, y, col_by = NULL, facet_by = NULL, xlab = NULL, ylab = NULL,
                              symm_x = TRUE, thr_x = NULL, thr_y = -log10(.05),
                              col_scale = NULL) {
  # p, a data frame containing rows with results from a statistical test
  # x, y, columns to use for the x and y axes in the plot (y will be -log10-transformed)
  # col_by, column to use for colouring points (if any)
  # symm_x, whether the x axis should be symmetric around 0
  # thr_x, thr_y, thresholds that should be marked on the axes (for x it will mark +/-thr_x).
  # NULL if no thresholds
  # col_scale, ggplot colour scale to use (e.g. scale_colour_brewer, scale_colour_viridis_c)
  
  plot_data <- select(p, {{x}}, {{y}}, {{col_by}}, {{facet_by}})
  if (ncol(select(p, {{x}})) > 1) stop("Provide one x and one y column each.")
  if (ncol(select(p, {{y}})) > 1) stop("Provide one x and one y column each.")
  if (ncol(select(p, {{col_by}})) > 1) stop("Provide at most one column for colouring by.")
  
  # Get column names to use for plotting and names to display
  xname <- colnames(plot_data)[1]
  yname <- colnames(plot_data)[2]
  xlab <- ifelse(is.null(xlab), xname, xlab)
  ylab <- ifelse(is.null(ylab), yname, ylab)
  
  plot <- ggplot(p)
  
  # Include colouring or not
  if (ncol(select(p, {{col_by}})) > 0) {
    col_name <- colnames(select(p, {{col_by}}))
    
    plot <- plot +
      geom_point(aes(x = .data[[xname]], y = -log10(.data[[yname]]), colour = .data[[col_name]])) +
      col_scale
  } else {
    plot <- plot + geom_point(aes(x = .data[[xname]], y = -log10(.data[[yname]])))
  }
  
  plot <- plot +
    geom_hline(yintercept = thr_y, linetype = "dotted", colour = "black") +
    labs(x = xlab, y = ylab) +
    theme_classic()
  
  # Add x thresholds
  if (is.numeric(thr_x)) {
    plot <- plot +
      geom_vline(xintercept = c(-thr_x, thr_x), linetype = "dotted", colour = "black")
  }
  
  # Update limits if symmetric x
  if (symm_x) {
    xlimit <- max(abs(plot_data[[xname]]))
    plot <- plot + xlim(-xlimit, xlimit)
  }
  
  # Add facetting
  if (ncol(select(p, {{facet_by}})) > 0) {
    facet_cols <- colnames(select(p, {{facet_by}}))
    plot <- plot + facet_wrap(facet_cols)
  }
  
  return(plot)
}

# Make beta-beta plot comparing slopes from linear regression against different covariates
# Small helper to get points to label in each quadrant
slice_quadr <- function(x, q1 = 0, q2 = 0, q3 = 0, q4 = 0) {
  bind_rows(
    x %>% filter(est_Plasma > 0, est_DBS > 0) %>%
      slice_max(est_Plasma + est_DBS, n = q1) %>%
      mutate(quadr = "q1"),
    x %>% filter(est_Plasma < 0, est_DBS > 0) %>%
      slice_max(abs(est_Plasma) + est_DBS, n = q2) %>%
      mutate(quadr = "q2"),
    x %>% filter(est_Plasma < 0, est_DBS < 0) %>%
      slice_max(abs(est_Plasma) + abs(est_DBS), n = q3) %>%
      mutate(quadr = "q3"),
    x %>% filter(est_Plasma > 0, est_DBS < 0) %>%
      slice_max(est_Plasma + abs(est_DBS), n = q4) %>%
      mutate(quadr = "q4")
  ) %>% mutate(label = str_extract(name, "^[^_]*"))
}
make_betabeta_plot <- function(linreg_res, resp,
                               filter_p = 1.01, filter_type = c("and", "or"),
                               paired_cor = NULL,
                               lbl_quadr = c(0, 0, 0, 0), lbl_size = 4) {
  # paired_cor, data frame from qc list with correlation across sample types. If provided,
  # points are coloured by correlation
  # lbl_quadr, number of assays to label in each quadrant (counter-clockwise from top right)
  
  plt_dat <- linreg_res %>%
    filter(response == resp) %>%
    pivot_wider(id_cols = name, values_from = c(est, p), names_from = sampletype) %>%
    # Filter p-values (both sampletypes or any)
    (function(x) {
      if (filter_type[1] == "and") {
        x %>% filter(p_Plasma < filter_p & p_DBS < filter_p)
        
      } else if (filter_type[1] == "or") {
        x %>% filter(p_Plasma < filter_p | p_DBS < filter_p)
        
      } else {
        message("filter_type should be 'and' or 'or' in make_betabeta_plot!")
        x
      }
    })()
  
  if (!is.null(paired_cor)) {
    plt_dat <- left_join(plt_dat, paired_cor, by = c("name" = "protein"))
  }
  
  plt <- ggplot(plt_dat, aes(x = est_Plasma, y = est_DBS)) +
    geom_hline(yintercept = 0, linetype = "dotted") +
    geom_vline(xintercept = 0, linetype = "dotted")
  
  if (!is.null(paired_cor)) {
    plt <- plt + geom_point(aes(fill = corr), shape = 21, colour = 1, alpha = .6, size = 2) +
      scale_fill_distiller(palette = "RdBu", direction = -1, limits = c(-1, 1)) +
      labs(fill = "Rho")
    
  } else {
    plt <- plt + geom_point(alpha = 0.6, size = 2)
  }
  
  # Make symmetric around 0 and make x and y limits the same
  xymax <- max(abs(c(plt_dat$est_Plasma, plt_dat$est_DBS)))
  xylim <- c(-xymax, xymax)
  xybrk <- pretty(xylim, min.n = 5)
  
  # Label points if desired
  if (any(lbl_quadr > 0)) {
    lbl_dat <- slice_quadr(plt_dat, lbl_quadr[1], lbl_quadr[2], lbl_quadr[3], lbl_quadr[4])
    plt <- plt +
      geom_text_repel(aes(label = label), data = lbl_dat, size = lbl_size)
  }
  
  plt <- plt +
    labs(x = "Beta (Plasma)", y = "Beta (DBS)") +
    scale_x_continuous(limits = xylim, breaks = xybrk) +
    scale_y_continuous(limits = xylim, breaks = xybrk) +
    theme_classic()
  
  plt
}

# Plot secretome location clusters against correlation
plot_cor_vs_secr <- function(cor_in, metadata, add_p = FALSE) {
  plt_dat <- cor_in %>%
    left_join(metadata$prot_info %>% select(protein, secretome_location), by = "protein") %>%
    # NA is not categorised, turn into character to behave like other categories
    mutate(secretome_location = case_when(is.na(secretome_location) ~ "No secretome cluster",
                                          TRUE ~ secretome_location)) %>%
    # Bunch together some categories of secreted proteins for more compact visualisation
    mutate(secretome_location = case_when(str_detect(secretome_location, "cluster|blood|Intracellular") ~
                                            secretome_location,
                                          TRUE ~ "Secreted - Other")) %>%
    # Add counts to the names
    add_count(secretome_location) %>%
    mutate(secretome_location = paste0(secretome_location, "\n(n = ", n, ")"))
  
  # Order by median
  med_order <- plt_dat %>% summarise(md = median(corr, na.rm = TRUE), .by = secretome_location) %>%
    arrange(md) %>% pull(secretome_location)
  
  plt_dat <- mutate(plt_dat, secretome_location = factor(secretome_location, levels = med_order))
  
  plt <- ggplot(plt_dat, aes(x = corr, y = secretome_location)) +
    geom_beeswarm(cex = .5, colour = "grey", alpha = .7) +
    geom_boxplot(width = .3, alpha = 0, linewidth = .8) +
    
    labs(x = "Spearman rho", y = NULL) +
    plot_theme(14, theme_classic()) +
    theme(panel.grid.major.x = element_line(colour = "grey85", linewidth = .3))
  
  if (add_p) {
    # Add wilcoxon test p-values
    plt <- plt +
      stat_compare_means(comparisons = combn(unique(as.character(plt_dat$secretome_location)),
                                             2, simplify = FALSE),
                         test = "wilcoxon.test") +
      scale_x_continuous(breaks = seq(-1, 1, by = .5),
                         minor_breaks = seq(-.75, .75, by = .5))
  } else {
    plt <- plt +
      scale_x_continuous(breaks = seq(-1, 1, by = .5),
                         minor_breaks = seq(-.75, .75, by = .5),
                         limits = c(-1, 1))
  }
  
  return(plt)
}

# Compute median values for proteins
comp_median_conc <- function(data_in, metadata, name = "") {
  data_in %>%
    add_metadata(metadata, sampletype, names_to = "protein") %>%
    mutate(sampletype = case_when(sampletype == "Plasma" ~ "plasma", TRUE ~ sampletype)) %>%
    summarise(median_conc = median(value, na.rm = TRUE),
              .by = c(protein, sampletype)) %>%
    mutate(sampletype = paste0("median_", name,
                               ifelse(nchar(name) > 0, "_", ""),
                               sampletype)) %>%
    pivot_wider(id_cols = protein, names_from = sampletype, values_from = median_conc)
}

get_median_conc_all <- function(data_raw, data_pqn, data_abd, metadata) {
  list(comp_median_conc(data_raw, metadata, "raw"),
       comp_median_conc(data_pqn, metadata, "pqn"),
       comp_median_conc(data_abd, metadata, "abd")) %>%
    reduce(function(x, y) {
      left_join(x, y, by = "protein")
    })
}

# Plot blood concentrations from HPA for different detectability categories
plot_blood_conc <- function(data_pqn, prot_dbs, prot_pla, metadata) {
  # Categorise proteins for plotting
  plt_dat <- metadata$prot_info %>%
    filter(protein %in% c(colnames(data_pqn), prot_dbs, prot_pla)) %>%
    select(protein, gene, blood_conc_ms) %>%
    mutate(categ = case_when(protein %in% colnames(data_pqn) ~ "Shared",
                             protein %in% prot_dbs ~ "DBS",
                             protein %in% prot_pla ~ "Plasma")) %>%
    # Look at distinct proteins within each category
    distinct(gene, blood_conc_ms, categ) %>%
    filter(!is.na(blood_conc_ms)) %>%
    # Reorder categories
    mutate(categ = factor(categ, levels = c("Plasma", "Shared", "DBS")))
  
  # Add counts to x labels
  count_df <- count(plt_dat, categ) %>%
    mutate(lbl = paste0(categ, "\nN = (", n, ")"))
  
  plt <- ggplot(plt_dat, aes(x = categ, y = blood_conc_ms)) +
    geom_beeswarm(aes(colour = categ), alpha = 1, size = 2.5, cex = 1) +
    geom_boxplot(alpha = 0, width = .1, linewidth = .8, outliers = FALSE) +
    scale_colour_manual(values = c("DBS" = "#FB9A99", "Plasma" = "#A6CEE3", "Shared" = "#1B9E77")) +
    scale_y_log10(breaks = c(1e4, 1e6, 1e8, 1e10, 1e12)) +
    scale_x_discrete(breaks = count_df$categ, labels = count_df$lbl) +
    labs(x = NULL, y = "Blood concentration [pg/L]") +
    plot_theme(12, theme_classic()) +
    theme(legend.position = "none",
          axis.line.x = element_blank(),
          axis.ticks.x = element_blank(),
          panel.grid.minor.y = element_line(colour = "grey95", linewidth = .25),
          panel.grid.major.y = element_line(colour = "grey90", linewidth = .5))
  
  return(plt)
}
# Test the concentration values 
test_blood_conc <- function(data_pqn, prot_dbs, prot_pla, metadata) {
  # Categorise proteins for testing
  test_dat <- metadata$prot_info %>%
    filter(protein %in% c(colnames(data_pqn), prot_dbs, prot_pla)) %>%
    select(protein, gene, blood_conc_ms) %>%
    mutate(categ = case_when(protein %in% colnames(data_pqn) ~ "Shared",
                             protein %in% prot_dbs ~ "DBS",
                             protein %in% prot_pla ~ "Plasma")) %>%
    # Look at distinct proteins within each category
    distinct(gene, blood_conc_ms, categ) %>%
    filter(!is.na(blood_conc_ms)) %>%
    # Reorder categories
    mutate(categ = factor(categ, levels = c("Plasma", "Shared", "DBS")))
  
  pairwise.wilcox.test(x = test_dat$blood_conc_ms, g = test_dat$categ, p.adjust.method = "none")$p.value
  
}

# Blood concentrations but with our data
plot_blood_conc2 <- function(data_raw, metadata, data_pqn, prot_pla, prot_dbs) {
  # Get median concentrations per sample type
  d <- data_raw %>%
    add_metadata(metadata, sampletype, method, names_to = "protein") %>%
    filter(method %in% c("DIA")) %>%
    mutate(proteome = case_when(protein %in% prot_pla ~ "Plasma",
                                protein %in% prot_dbs ~ "DBS",
                                protein %in% colnames(data_pqn) ~ "Shared")) %>%
    filter(!is.na(proteome)) %>%
    filter(proteome == sampletype | proteome == "Shared") %>%
    summarise(median_conc = median(value, na.rm = TRUE),
              .by = c(protein, sampletype, method, proteome)) %>%
    mutate(proteome = case_when(proteome %in% c("Plasma", "DBS") ~ proteome,
                                proteome == "Shared" ~ paste0(proteome, " ", sampletype))) %>%
    mutate(proteome = factor(proteome, levels = c("Plasma", "Shared Plasma", "Shared DBS", "DBS")))
  
  n_df <- count(d, proteome) %>%
    mutate(y = max(d$median_conc) + 1)
  
  ggplot(d, aes(x = proteome, y = median_conc)) +
    geom_beeswarm(aes(colour = proteome), alpha = 1, size = 2.5, cex = .5, show.legend = FALSE) +
    geom_boxplot(alpha = 0, width = .1, linewidth = .8, outliers = FALSE) +
    geom_text(aes(x = proteome, y = y, label = n), data = n_df) +
    scale_colour_manual(values = c("DBS" = "#FB9A99", "Plasma" = "#A6CEE3",
                                   "Shared Plasma" = "#1B9E67", "Shared DBS" = "#1B9E87")) +
    labs(x = "Proteome", y = "Median DIA intensity (log2)") +
    ylim(2, 25) +
    plot_theme(12, theme_classic()) +
    theme(plot.title = element_text(hjust = .5),
          panel.grid.major.y = element_line(colour = "grey90"))
}
test_blood_conc2 <- function(data_raw, metadata, data_pqn, prot_pla, prot_dbs) {
  d <- data_raw %>%
    add_metadata(metadata, sampletype, method, names_to = "protein") %>%
    filter(method %in% c("DIA")) %>%
    mutate(proteome = case_when(protein %in% prot_pla ~ "Plasma",
                                protein %in% prot_dbs ~ "DBS",
                                protein %in% colnames(data_pqn) ~ "Shared")) %>%
    filter(!is.na(proteome)) %>%
    filter(proteome == sampletype | proteome == "Shared") %>%
    summarise(median_conc = median(value, na.rm = TRUE),
              .by = c(protein, sampletype, method, proteome)) %>%
    mutate(proteome = case_when(proteome %in% c("Plasma", "DBS") ~ proteome,
                                proteome == "Shared" ~ paste0(proteome, " ", sampletype))) %>%
    mutate(proteome = factor(proteome, levels = c("Plasma", "Shared Plasma", "Shared DBS", "DBS")))
  
  pairwise.wilcox.test(x = d$median_conc, g = d$proteome, p.adjust.method = "none")$p.value
}

# Look at duplicated proteins in the main analysis
make_dupl_df <- function(metadata) {
  dupl_prot <- metadata$prot_info %>%
    filter(detectability_dbs > 75, detectability_plasma > 75) %>%
    filter(duplicated(gene)) %>%
    pull(gene) %>% unique()
  # Get assays with proteins measured by multiple assays
  dp_df <- metadata$prot_info %>%
    filter(detectability_dbs > 75, detectability_plasma > 75) %>%
    filter(gene %in% dupl_prot) %>%
    select(protein, gene, method, contains("secret"), contains("cluster"))
}

# Make an upset plot of duplicated proteins (origin and count)
plot_dupl_prot_upset <- function(dupl_df) {
  
  dupl_method <- dupl_df %>%
    group_by(gene) %>% nest() %>%
    mutate(lst = map(data, function(x) {
      # Make data frame for upset function with logical for each method
      data.frame(PEA = "PEA" %in% x$method,
                 DIA = "DIA" %in% x$method,
                 PRM = "PRM" %in% x$method,
                 NULISA = "NULISA" %in% x$method,
                 n = nrow(x))
    })) %>%
    select(-data) %>% unnest(lst) %>%
    ungroup() %>%
    # Sort counts in descending order for aesthetics
    mutate(n = factor(n, levels = as.character(sort(as.numeric(unique(n)), decreasing = TRUE))))
  
  upset(dupl_method, colnames(dupl_method)[2:5],
        base_annotations = list("Intersection size" = intersection_size(
          mapping = aes(fill = n), text = list(colour = 1),
        ) +
          scale_fill_viridis_d(option = "G") +
          labs(fill = "Number of\nassays")),
        name = "") &
    theme(axis.text = element_text(colour = 1))
}

calc_dupl_prot_corr <- function(data_in, metadata, dupl_df) {
  # Calculate correlations for each pair of assays targeting the same protein
  data_in %>% remove_repl(metadata) %>%
    select(samples, !!dupl_df$protein) %>%
    add_metadata(metadata, sampletype, gene) %>%
    group_by(gene, sampletype) %>% nest() %>%
    mutate(corr = map(data, function(x) {
      # Get correlations for all, then pick out a diagonal and get unique pairs
      cr <- x %>%
        pivot_wider(id_cols = samples) %>%
        column_to_rownames("samples") %>%
        cor(use = "pairwise.complete.obs", method = "spearman") %>%
        as.data.frame() %>% rownames_to_column("prot1") %>%
        pivot_longer(-prot1, names_to = "prot2", values_to = "corr") %>%
        filter(prot1 != prot2) %>% rowwise() %>%
        mutate(prots = paste(sort(c(prot1, prot2)), collapse = "___")) %>%
        ungroup() %>% distinct(prots, .keep_all = TRUE) %>% select(-prots)
    })) %>% select(-data) %>% unnest(corr) %>%
    # Add column stating which methods are involved
    left_join(metadata$prot_info %>% select(protein, method1 = method), by = c("prot1" = "protein")) %>%
    left_join(metadata$prot_info %>% select(protein, method2 = method), by = c("prot2" = "protein")) %>%
    rowwise() %>%
    mutate(methods = paste(sort(c(method1, method2)), collapse = ";")) %>%
    ungroup() %>%
    select(-method1, -method2)
}

make_dupl_prot_corr_tbl <- function(dupl_corr, da_in) {
  # Add logFC differences between the paired proteins
  tbl_df <- dupl_corr %>%
    left_join(da_in$results %>% select(prot1 = name, logfc1 = logFC), by = "prot1") %>%
    left_join(da_in$results %>% select(prot2 = name, logfc2 = logFC), by = "prot2") %>%
    mutate(logfc_diff = logfc2 - logfc1)
  
  tbl <- tbl_df %>%
    # By method combination and sampletype, as well as by just sampletype (overview)
    summarise(n_assays = length(unique(c(prot1, prot2))),
              median_cor = round(median(corr), 2),
              range_cor = paste0("[", round(min(corr), 2), ",",
                                 round(max(corr), 2), "]"),
              median_logfc_diff = round(median(logfc_diff), 2),
              range_logfc_diff = paste0("[", round(min(logfc_diff), 2), ",",
                                        round(max(logfc_diff), 2), "]"),
              .by = sampletype) %>%
    mutate(methods = "all", .after = sampletype) %>%
    bind_rows(
      summarise(tbl_df,
                n_assays = length(unique(c(prot1, prot2))),
                median_cor = round(median(corr), 2),
                range_cor = paste0("[", round(min(corr), 2), ",",
                                   round(max(corr), 2), "]"),
                median_logfc_diff = round(median(logfc_diff), 2),
                range_logfc_diff = paste0("[", round(min(logfc_diff), 2), ",",
                                          round(max(logfc_diff), 2), "]"),
                .by = c(methods, sampletype))
    ) %>%
    arrange(methods, sampletype)
  
}

# Confusing plot with correlations and differences in log2fc between assays targeting the same proteins
make_dupl_prot_corr_fc_plot <- function(dupl_corr, metadata, dupl_df, da_in) {
  # dupl_df, data frame with duplicated proteins
  # da_in, differential abundance results
  
  dupl_count <- count(dupl_df, gene)
  
  dupl_diff <- dupl_df %>% left_join(da_in$results %>% select(name, logFC), by = c("protein" = "name")) %>%
    select(protein, gene, logFC, method) %>%
    arrange(gene, method) %>%
    group_by(gene) %>% nest() %>%
    mutate(av_diff = map(data, function(x) {
      combs <- combn(x$protein, 2, simplify = FALSE)
      lapply(combs, function(y) {
        data.frame(
          prots = paste(sort(y), collapse = "___"),
          # 2 - 1
          logfc_diff = (x %>% filter(protein == y[2]) %>% pull(logFC)) -
            (x %>% filter(protein == y[1]) %>% pull(logFC)),
          methods = paste(sort(x %>% filter(protein %in% y) %>% pull(method), decreasing = TRUE), collapse = " - ")
        )
      }) %>% bind_rows()
    })) %>% select(-data) %>% unnest(av_diff)
  
  # df with correlations and logFC differences
  dupl_corr_n_diff <- dupl_corr %>%
    rowwise() %>%
    mutate(prots = paste(sort(c(prot1, prot2)), collapse = "___")) %>%
    ungroup() %>%
    select(-methods, -prot1, -prot2) %>%
    left_join(dupl_diff, by = c("gene", "prots"))
  
  # Make two rows of facetted plots
  grps <- sort(unique(dupl_corr_n_diff$methods))
  spl <- split(grps, cut(seq_along(grps), 2, labels = FALSE))
  
  imap(spl, function(mt, i) {
    dupl_corr_n_diff %>%
      filter(methods %in% mt) %>%
      ggplot(aes(x = corr, y = logfc_diff)) +
      geom_hline(yintercept = 0, linetype = 3) +
      geom_vline(xintercept = 0, linetype = 3) +
      geom_line(aes(group = gene)) +
      geom_point(aes(fill = methods), show.legend = FALSE,
                 colour = 1, size = 2, shape = 21) +
      geom_boxplot(aes(x = corr, y = -10), alpha = 0, outliers = FALSE) +
      facet_grid2(rows = vars(sampletype), cols = vars(methods)) +
      xlim(-1, 1) + ylim(-11, 11) +
      scale_fill_brewer(palette = ifelse(i > 1.5, "Pastel2", "Pastel1")) +
      labs(x = "Spearman rho", y = "Log2(FC) difference") +
      theme_bw()
  }) %>% wrap_plots(nrow = 2)
}

# Circos plot of HPA annotations of sampletype-specific and shared proteins
plot_prot_hpa_circos <- function(data_pqn, prot_pla, prot_dbs, metadata) {
  metadata$prot_info %>%
    select(protein, gene, contains("secretome"), contains("cluster")) %>%
    mutate(det_cat = case_when(protein %in% colnames(data_pqn) ~ "Shared",
                               protein %in% prot_pla ~ "Plasma",
                               protein %in% prot_dbs ~ "DBS")) %>%
    filter(!is.na(det_cat)) %>%
    # Keep unique proteins in each category
    filter(!duplicated(gene), .by = det_cat) %>%
    select(-protein) %>%
    # Combine clusters if the same cell type/tissue/etc
    mutate(across(contains("cluster"), function(x) {
      str_extract(x, "(?<=: ).+(?= - )")
    })) %>%
    # Further group blood cell categories
    mutate(blood_expression_cluster = case_when(
      str_detect(blood_expression_cluster, "^T-") ~ "T-cells",
      str_detect(blood_expression_cluster, "Dendritic|DCs") ~ "Dendritic cells",
      TRUE ~ blood_expression_cluster
    )) %>%
    pivot_longer(-c(gene, det_cat)) %>%
    # Order detectability categories
    mutate(det_cat = factor(det_cat, levels = c("DBS", "Shared", "Plasma"))) %>%
    # Replace NA with a value
    mutate(value = if_else(is.na(value), "No cluster annotation", value)) %>%
    # Make one plot per HPA expression category
    group_by(name) %>% nest() %>%
    mutate(plt = map(data, function(x) {
      
      plt_dat <- count(x, det_cat, value)
      colr <- c("DBS" = "#FB9A99", "Plasma" = "#A6CEE3", "Shared" = "#1B9E77")
      ttl <- str_replace_all(name, "_", " ") %>% str_to_sentence()
      
      make_chord(plt_dat, colr, title = ttl)
      
    }))
  
  NULL
}

make_chord <- function(d, colr, title = "") {
  # Make base plot
  chordDiagram(d, annotationTrack = "grid",
               preAllocateTracks = list(track.height = .1),
               grid.col = colr)
  title(title)
  
  # Chagne labels and ticks
  circos.trackPlotRegion(
    track.index = 1,
    panel.fun = function(x, y) {
      sector <- get.cell.meta.data("sector.index")
      xlim <- get.cell.meta.data("xlim")
      ylim <- get.cell.meta.data("ylim")
      
      # Add axis ticks + count labels along the perimeter
      circos.axis(
        h = "bottom",
        # major.at = seq(0, floor(xlim[2]), by = 50),
        labels.cex = 0.5,
        minor.ticks = 0,
        track.index = 1
      )
      
      # Sector name label
      circos.text(
        CELL_META$xcenter, ylim[1] + 0.75,
        sector,
        facing = "clockwise",
        niceFacing = TRUE,
        adj = c(0, 0.5),
        cex = 0.8
      )
    },
    bg.border = NA
  )
}

# Correlation of proteins to HBA1 (for hematocrit investigation)
correlate_hba <- function(data_in, metadata) {
  prots <- colnames(data_in); prots <- prots[-which(prots %in% c("samples", "HBA1_DIA"))]
  
  d <- data_in %>% add_metadata(metadata, sampletype, long_out = FALSE)
  d_pla <- filter(d, sampletype == "Plasma")
  d_dbs <- filter(d, sampletype == "DBS")
  
  hba_cor <- lapply(prots, function(prot) {
    # Return list with NAs if error due to no values
    tst_pla <- tryCatch(cor.test(d_pla[["HBA1_DIA"]], d_pla[[prot]],
                                 method = "spearman", use = "pairwise.complete.obs"),
                        error = function(e) list(estimate = NA, p.value = NA))
    tst_dbs <- tryCatch(cor.test(d_dbs[["HBA1_DIA"]], d_dbs[[prot]],
                                 method = "spearman", use = "pairwise.complete.obs"),
                        error = function(e) list(estimate = NA, p.value = NA))
    
    data.frame(protein = c(prot, prot), sampletype = c("Plasma", "DBS"),
               cor = c(unname(tst_pla$estimate), unname(tst_dbs$estimate)),
               p = c(tst_pla$p.value, tst_dbs$p.value))
  }) %>% bind_rows() %>%
    mutate(fdr = p.adjust(p, method = "fdr"), .by = sampletype)
  
  return(hba_cor)
}
plot_hba_cor <- function(hba_cor, metadata) {
  hba_cor_df <- left_join(hba_cor, metadata$prot_info %>% select(protein, method), by = "protein") %>%
    mutate(sampletype = factor(sampletype, levels = c("Plasma", "DBS")),
           method = factor(method, levels = c("DIA", "PEA", "NULISA", "PRM")))
  
  # Get correlations where p and fdr are below .05
  p_df <- hba_cor_df %>%
    filter(p < .05) %>%
    slice_max(order_by = p, n = 1, by = sampletype, with_ties = FALSE) %>%
    mutate(type = "P-value") %>%
    bind_rows(
      hba_cor_df %>%
        filter(fdr < .05) %>%
        slice_max(order_by = fdr, n = 1, by = sampletype, with_ties = FALSE) %>%
        mutate(type = "FDR")
    ) %>%
    select(sampletype, cor, type)
  # duplicate to get on both sides
  p_df <- bind_rows(p_df, mutate(p_df, cor = -cor))
  
  colrs <- c("PRM" = "#1375BD", "NULISA" = "#26A9E1",
             "PEA" = "#13A79F", "DIA" = "#2BB672")
  
  hist <- ggplot(hba_cor_df, aes(x = cor, fill = method)) +
    geom_vline(aes(xintercept = cor, linetype = type), data = p_df, show.legend = FALSE) +
    scale_linetype_manual(values = c("P-value" = 3, "FDR" = 2)) +
    geom_histogram(colour = 1, linewidth = .25) +
    facet_grid(cols = vars(sampletype)) +
    scale_fill_manual(values = colrs) +
    xlim(-1.05, 1.05) +
    labs(x = "HBA1 correlation (Spearman)", fill = "Method", linetype = "Significance\nthreshold") +
    theme_classic()
  
  dens <- ggplot(hba_cor_df %>%
                   mutate(method = factor(method, levels = c("PRM", "PEA", "NULISA", "DIA"))),
                 aes(x = cor, y = method, colour = method, fill = method)) +
    geom_vline(aes(xintercept = cor, linetype = type), data = p_df) +
    scale_linetype_manual(values = c("P-value" = 3, "FDR" = 2)) +
    geom_density_ridges(alpha = .4, scale = 1.25, show.legend = FALSE) +
    facet_grid(cols = vars(sampletype)) +
    scale_colour_manual(values = colrs) +
    scale_fill_manual(values = colrs) +
    xlim(-1.05, 1.05) +
    labs(x = "HBA1 correlation (Spearman)", linetype = "Significance\nthreshold") +
    theme_classic()
  
  # Scatter plot with densities on the sides
  scatter_dat <- hba_cor_df %>%
    pivot_wider(id_cols = c(protein, method), names_from = sampletype, values_from = cor) %>%
    filter(complete.cases(.))
  # Label some of the more extreme points
  lbl_dat <- bind_rows(
    slice_min(scatter_dat, DBS, n = 5),
    slice_max(scatter_dat, DBS, n = 5),
    slice_max(scatter_dat, Plasma, n = 5),
    slice_max(scatter_dat, DBS + Plasma, n = 6)
  ) %>% distinct() %>%
    left_join(metadata$prot_info %>% select(protein, gene), by = "protein")
  scatter <- ggplot(scatter_dat, aes(x = Plasma, y = DBS)) +
    geom_hline(yintercept = 0, linetype = 3, colour = "grey85") +
    geom_vline(xintercept = 0, linetype = 3, colour = "grey85") +
    geom_vline(aes(xintercept = cor, linetype = type),
               colour = "grey", show.legend = FALSE,
               data = filter(p_df, sampletype == "Plasma")) +
    geom_hline(aes(yintercept = cor, linetype = type),
               colour = "grey", show.legend = FALSE,
               data = filter(p_df, sampletype == "DBS")) +
    scale_linetype_manual(values = c("P-value" = 3, "FDR" = 2)) +
    geom_abline(slope = 1, intercept = 0, linetype = 3, colour = "grey85") +
    geom_point(aes(colour = method), alpha = 1, size = 2) +
    geom_text_repel(aes(label = gene), data = lbl_dat) +
    scale_colour_manual(values = colrs) +
    xlim(-1, 1) + ylim(-1, 1) +
    labs(x = "HBA1 correlation, Plasma", y = "HBA1 correlation, DBS", colour = "Platform") +
    # theme_classic() +
    plot_theme(base_theme = theme_classic()) +
    theme(legend.position = "inside", legend.position.inside = c(0.15, .85))
  sc_dens_plasma <- hba_cor_df %>%
    # Remove points that are NA in any of the sample types to not get density where there are no points in the scatter plot
    filter(!is.na(cor)) %>%
    filter(n() > 1, .by = protein) %>%
    filter(sampletype == "Plasma") %>%
    select(cor, method) %>%
    ggplot() +
    geom_vline(xintercept = 0, linetype = 3, colour = "grey85") +
    geom_vline(aes(xintercept = cor, linetype = type),
               colour = "grey", show.legend = FALSE,
               data = filter(p_df, sampletype == "Plasma")) +
    geom_density(aes(x = cor, y = after_stat(scaled), colour = method),
                 linewidth = .75, show.legend = FALSE) +
    xlim(-1, 1) +
    scale_colour_manual(values = colrs) +
    scale_linetype_manual(values = c("P-value" = 3, "FDR" = 2)) +
    theme_void()
  sc_dens_dbs <- hba_cor_df %>%
    filter(!is.na(cor)) %>%
    filter(n() > 1, .by = protein) %>%
    filter(sampletype == "DBS") %>%
    select(cor, method) %>%
    ggplot() +
    geom_hline(yintercept = 0, linetype = 3, colour = "grey85") +
    geom_hline(aes(yintercept = cor, linetype = type),
               colour = "grey", show.legend = FALSE,
               data = filter(p_df, sampletype == "DBS")) +
    geom_density(aes(x = after_stat(scaled), y = cor, colour = method),
                 linewidth = .75, show.legend = FALSE) +
    ylim(-1, 1) +
    scale_colour_manual(values = colrs) +
    scale_linetype_manual(values = c("P-value" = 3, "FDR" = 2)) +
    theme_void()
  scatter2 <- wrap_plots(sc_dens_plasma, plot_spacer(),
                         scatter, sc_dens_dbs,
                         design = "AAAB\nCCCD\nCCCD\nCCCD")
  
  list(hist = hist, dens = dens, scatter = scatter, scatter2 = scatter2)
}

# Compare measured absolute concentrations to concentrations from HPA
make_conc_comp_plots <- function(data_raw, metadata) {
  # Read HPA data
  data_hpa <- read.csv("../../Data/external/conc_paired_with_hpa.csv")
  
  conc <- data_raw %>%
    remove_repl(metadata) %>%
    add_metadata(metadata, sampletype, c(method, gene, uniprot, unit), names_to = "protein") %>%
    filter(gene %in% data_hpa$gene, unit %in% c("pmol_ul", "pg/mL")) %>%
    mutate(value = 2**value) %>%
    # Add molecular weights for conversion to pg/ml
    left_join(data_hpa %>% distinct(gene, mw), by = "gene") %>%
    mutate(value = case_when(sampletype == "DBS" ~ value * 8, TRUE ~ value)) %>%
    mutate(value = case_when(unit == "pmol_ul" ~ value * mw * 1e3, TRUE ~ value)) %>%
    summarise(mean = mean(value, na.rm = TRUE),
              median = median(value, na.rm = TRUE),
              sd = sd(value, na.rm = TRUE),
              .by = c(sampletype, protein)) %>%
    left_join(metadata$prot_info %>% select(protein, gene, method, unit), by = "protein") %>%
    # Add HPA concentrations
    left_join(data_hpa %>% distinct(gene, hpa_im_pgml, hpa_ms_pgml), by = "gene") %>%
    mutate(method = case_when(method == "PRM" ~ method,
                              TRUE ~ paste0(method, " (absolute)")))
  
  # Get normalised coordinates on a log scale
  log_npc <- function(r, lims, base = 10) {
    base ** (log(lims[1], base = base) + r * diff(log(range(lims), base = base)))
  }
  
  # Function for plotting
  plt_fun <- function(plt_dat, x, y, xname = x, yname = y, title = NULL,
                      lines = c("10x", "lm"), pt_col = "black", lm_col =  "red") {
    plt_dat <- filter(plt_dat, complete.cases(plt_dat))
    
    # Some stuff to write in the plot
    rho <- cor(plt_dat[[x]], plt_dat[[y]], method = "spearman", use = "pairwise.complete.obs")
    
    # Set x and y axis limits to the same values
    xylims <- c(min(c(plt_dat[[x]], plt_dat[[y]]), na.rm = TRUE),
                max(c(plt_dat[[x]], plt_dat[[y]]), na.rm = TRUE))
    # Set ticks
    xyticks <- 10**seq(-5, 15)
    xyticks <- xyticks[xyticks > xylims[1] & xyticks < xylims[2]]
    
    # Get medians to compare
    medrat <- median(plt_dat[[y]] / plt_dat[[x]])
    
    plt <- ggplot(plt_dat, aes(x = .data[[x]], y = .data[[y]])) +
      geom_abline(slope = 1, intercept = 0, linetype = 2)
    
    # Add lines at 10x concentration difference or linear fit
    if (lines[1] == "10x") {
      # Add info on how many are within 10x up or down from HPA
      within10 <- plt_dat %>%
        summarise(w = mean(mean < hpa_pgml * 10 & mean > hpa_pgml / 10) * 100) %>%
        pull(w) %>% round(0)
      
      plt <- plt +
        geom_abline(slope = 1, intercept = -1, linetype = 3) +
        geom_abline(slope = 1, intercept = 1, linetype = 3) +
        annotate("text",
                 x = log_npc(.975, xylims, 10),
                 y = log_npc(0, xylims, 10),
                 label = paste0(within10, "% within 10x"),
                 hjust = 1)
      
    } else if (lines[1] == "lm") {
      # Get slope on log10 scale
      slp <- lm(as.formula(paste0(y, " ~ ", x)), plt_dat %>%
                  mutate(!!x := log10(get(x)),
                         !!y := log10(get(y))))[["coefficients"]][x]
      plt <- plt +
        geom_smooth(method = "lm", formula = y ~ x, se = FALSE, colour = lm_col) +
        annotate("text",
                 x = log_npc(.025, xylims, 10),
                 y = log_npc(.85, xylims, 10),
                 label = paste0("slope = ", round(slp, 2)),
                 hjust = 0)
    }
    
    plt <- plt +
      geom_point(colour = pt_col, alpha = .7, size = 2) +
      annotate("text",
               x = log_npc(.025, xylims, 10),
               y = log_npc(.95, xylims, 10),
               label = paste0("rho = ", round(rho, 2)),
               hjust = 0) +
      annotate("text",
               x = log_npc(.025, xylims, 10),
               y = log_npc(.9, xylims, 10),
               label = paste0("n = ", nrow(plt_dat)),
               hjust = 0) +
      annotate("text",
               x = log_npc(.975, xylims, 10),
               y = log_npc(.05, xylims, 10),
               label = paste0(switch(lines[1], "10x" = "", "lm" = "DBS "),
                              "median ", round(medrat, 2), "x of ",
                              switch(lines[1], "10x" = "HPA", "lm" = "plasma")),
               hjust = 1) +
      scale_x_log10(limits = xylims, breaks = xyticks,
                    labels = parse(text = paste0("10^", log10(xyticks)))) +
      scale_y_log10(limits = xylims, breaks = xyticks,
                    labels = parse(text = paste0("10^", log10(xyticks)))) +
      labs(title = title, x = xname, y = yname) +
      theme_classic()
  }
  
  dbs_plasma_plts <- conc %>%
    select(protein, gene, mean, sampletype, method) %>%
    pivot_wider(id_cols = c(protein, method, gene), names_from = sampletype, values_from = mean) %>%
    group_by(method) %>% nest() %>%
    mutate(plt = map(data, function(plt_dat) {
      # Genes to label
      # lbl_gene <- switch(method,
      #                    "PRM" = c("HBA1_PRM", "APOA4_ALVQQMEQLR_PRM"),
      #                    "NULISA (absolute)" = c("IL1B_NULISA_AQ", "IKBKG_NULISA_AQ"))
      lbl_gene <- plt_dat %>%
        mutate(conc_diff = abs(log10(Plasma) - log10(DBS))) %>%
        # (one per gene)
        slice_max(conc_diff, n = 1, by = gene) %>%
        slice_max(conc_diff, n = 3) %>%
        pull(protein)
      
      plt_fun(plt_dat, x = "Plasma", y = "DBS",
              xname = "Plasma concentration [pg/mL]",
              yname = "DBS concentration [pg/mL]",
              lines = "lm", title = method,
              pt_col = ifelse(method == "PRM", "#FDBF6F", "#FB9A99"),
              lm_col = ifelse(method == "PRM", "#FDBF6F", "#FB9A99")) +
        geom_text_repel(aes(label = gene), data = plt_dat %>% filter(protein %in% lbl_gene),
                        nudge_x = .5)
    }))
  
  hpa_plts_plasma <- conc %>%
    select(protein, gene, mean, hpa_ms_pgml, hpa_im_pgml, sampletype, method) %>%
    filter(sampletype == "Plasma") %>%
    pivot_longer(c(hpa_ms_pgml, hpa_im_pgml), names_to = "hpa_type", values_to = "hpa_pgml") %>%
    group_by(hpa_type, method) %>% nest() %>%
    mutate(plt = map(data, function(plt_dat) {
      # Mark those deviating the most from the middle line
      lbl_gene <- plt_dat %>%
        mutate(conc_diff = abs(log10(mean) - log10(hpa_pgml))) %>%
        # (one per gene)
        slice_max(conc_diff, n = 1, by = gene) %>%
        slice_max(conc_diff, n = 3) %>%
        pull(protein)
      
      plt_fun(plt_dat, x = "hpa_pgml", y = "mean",
              xname = switch(hpa_type,
                             "hpa_ms_pgml" = "Plasma PeptideAtlas [pg/mL]",
                             "hpa_im_pgml" = "HPA immunoassay [pg/mL]"),
              yname = "This study, Plasma [pg/mL]",
              title = if (hpa_type == "hpa_ms_pgml") method else NULL, lines = "10x",
              pt_col = ifelse(method == "PRM", "#FDBF6F", "#FB9A99")) +
        geom_text_repel(aes(label = gene),
                        # draw some separately to avoid overlap and being pushed out of frame
                        data = plt_dat %>% filter(protein %in% lbl_gene) %>%
                          filter(!gene %in% c("SERPINF2", "IL6", "IL4", "IL1B", "APOA2")),
                        nudge_x = -0.25, nudge_y = -0.25) +
        geom_text_repel(aes(label = gene),
                        data = plt_dat %>% filter(protein %in% lbl_gene) %>%
                          filter(gene %in% c("SERPINF2"))) +
        geom_text_repel(aes(label = gene),
                        data = plt_dat %>% filter(protein %in% lbl_gene) %>%
                          filter(gene %in% c("IL6", "IL4", "APOA2", "IL1B")),
                        nudge_x = -0.25)
    }))
  hpa_plts_dbs <- conc %>%
    select(protein, gene, mean, hpa_ms_pgml, hpa_im_pgml, sampletype, method) %>%
    filter(sampletype == "DBS") %>%
    pivot_longer(c(hpa_ms_pgml, hpa_im_pgml), names_to = "hpa_type", values_to = "hpa_pgml") %>%
    group_by(hpa_type, method) %>% nest() %>%
    mutate(plt = map(data, function(plt_dat) {
      lbl_gene <- plt_dat %>%
        mutate(conc_diff = abs(log10(mean) - log10(hpa_pgml))) %>%
        # (one per gene)
        slice_max(conc_diff, n = 1, by = gene) %>%
        slice_max(conc_diff, n = 3) %>%
        pull(protein)
      
      plt_fun(plt_dat, x = "hpa_pgml", y = "mean",
              xname = switch(hpa_type,
                             "hpa_ms_pgml" = "Plasma PeptideAtlas [pg/mL]",
                             "hpa_im_pgml" = "HPA immunoassay [pg/mL]"),
              yname = "This study, DBS [pg/mL]",
              title = if (hpa_type == "hpa_ms_pgml") method else NULL, lines = "10x",
              pt_col = ifelse(method == "PRM", "#FDBF6F", "#FB9A99")) +
        geom_text_repel(aes(label = gene), data = plt_dat %>% filter(protein %in% lbl_gene))
    }))
  
  # return(list(ms = select(plt_ms, -data), im = select(plt_im, -data)))
  return(list(sampletype = select(dbs_plasma_plts, -data),
              hpa_plasma = select(hpa_plts_plasma, -data),
              hpa_dbs = select(hpa_plts_dbs, -data)))
}

# Plots of absolute concentrations, code modified from Annika
make_ranked_conc_plot <- function( df, sampletype_i, method_i, y_limits){
  # y_limits, y-axis limits on log10 scale
  df <- df |>
    arrange(gene, Gene_extended) |>
    group_by(gene, method) |>
    mutate(
      peptide_num = match(Gene_extended, unique(Gene_extended))
    ) |>
    ungroup() |>
    mutate(Plot_Label = case_when(
      method == "PRM" ~ paste0(gene, "_pept", peptide_num),
      TRUE            ~ Gene_extended
    ))
  
  plot_data <- df |>
    filter(sampletype == sampletype_i, method == method_i) |>
    filter(!is.na(median_conc)) |>
    mutate(log_median = log10(median_conc)) |>
    arrange(desc(log_median)) |>
    mutate(Rank = row_number()) 
  
  unit_name <- plot_data$unit[1]
  color_i <- case_when(
    sampletype_i == "Plasma" ~ "#A6CEE3",
    sampletype_i == "DBS"    ~ "#FB9A99",
    TRUE                     ~ "grey"
  )
  
  ## Pick targets to highlight:
  total_rows <- nrow(plot_data)
  highlight_indices <- c(
    1, 2, 3, 4, 5,                    # Top highest abundance
    round(total_rows * 0.25),         # Medium-high
    round(total_rows * 0.50),         # Exact middle (Medium)
    round(total_rows * 0.75),         # Medium-low
    (total_rows - 2), (total_rows - 1), total_rows # Lowest abundance
  )
  
  highlight_indices <- unique(highlight_indices) # remove any duplicates
  
  highlight_data <- plot_data %>% 
    slice(highlight_indices)
  
  ## Define y-axis breaks:
  y_powers <- seq(floor(y_limits[1]), ceiling(y_limits[2]), by = 1)
  y_breaks <- 10**y_powers
  y_limits <- 10**y_limits
  
  ## Create the plot:
  ggplot(plot_data, aes(x = Rank, y = median_conc)) +
    geom_point( col = color_i) +
    geom_point(data = highlight_data, color = "#212529", size = 2) +
    geom_text_repel(
      data = highlight_data,
      aes(label = Plot_Label),
      color = "#4a4a4a",
      fontface = "bold",
      size = 3.5,
      nudge_x = total_rows * 0.05,
      direction = "both",
      segment.color = "grey50", 
      segment.size = 0.5,
      max.overlaps = Inf
    ) +
    # scale_y_continuous(limits = y_limits, breaks = y_breaks) +
    scale_y_log10(limits = y_limits, breaks = y_breaks,
                  labels = parse(text = paste0("10^", y_powers))) +
    theme_classic() +
    labs(
      y = paste0("Concentration [", unit_name, "]"), 
      x = "Assays ranked by concentration"#,
    ) +
    theme(
      plot.title = element_text(face = "bold", hjust = 0.5, size = 18),
      axis.ticks.x = element_line(),
      axis.title.x = element_text(size = 16, face = "bold"),
      axis.title.y = element_text(size = 16, face = "bold"),
      axis.text.x = element_text(vjust = 0.5, size = 14), 
      axis.text.y = element_text(size = 14),
      axis.ticks.y = element_line()
    )
}

write_ranked_conc_plots <- function(conc_file) {
  conc_methods <- unique(conc_file$method)
  sample_types <- c("Plasma", "DBS")
  
  plot_list <- list()
  
  for (method in conc_methods) {
    
    # Find the global min and max log10 concentrations for THIS method across BOTH sample types
    method_limits <- conc_file |> 
      filter(method == !!method, !is.na(median_conc)) |> 
      summarize(
        min_log = min(log10(median_conc)),
        max_log = max(log10(median_conc))
      )
    
    # Pad limits slightly so the points at the absolute top/bottom aren't cut off by the border
    shared_limits <- c(floor(method_limits$min_log), ceiling(method_limits$max_log))
    
    
    for (stype in sample_types) {
      p <- make_ranked_conc_plot(conc_file, sampletype_i = stype, method_i = method, y_limits = shared_limits)
      if (!is.null(p)) {
        plot_list[[length(plot_list) + 1]] <- p
      }
    }
  }
  
  file_name <- make_filename("analysis", "ranked_concentration_plots.pdf")
  
  final_grid <- wrap_plots(plot_list, ncol = 2, axis_titles = "collect") +
    plot_annotation(tag_levels = 'a') &
    theme(plot.tag = element_text(size = 18))
  final_grid <- final_grid & coord_cartesian(xlim = c(0, 170))
  
  ggsave(
    filename = file_name,
    plot = final_grid,
    device = "pdf",
    width = 10,     
    height = 10,
    units = "in",
    dpi = 300,
    useDingbats = T
  )
}

