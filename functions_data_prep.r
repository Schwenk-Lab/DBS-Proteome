### Data prep functions

# Get protein measurements
get_values <- function(list_in) {
  list_in[["data"]]
}

# Get sample and protein info
get_metadata <- function(list_in) {
  list_in[["metadata"]]
}

# Apply ProtPQN
run_pqn <- function(data_raw, metadata) {
  # Per method (or unit to separate nulisa absolute from relative quantification)
  pqn_dat <- lapply(unique(metadata$prot_info$unit), function(u) {
    per_sampletype <- lapply(unique(metadata$samp_info$sampletype), function(st) {
      samp_to_use <- metadata$samp_info %>% filter(sampletype == st) %>% pull(samples)
      prot_to_use <- metadata$prot_info %>% filter(protein %in% colnames(data_raw), unit == u) %>%
        pull(protein)
      
      data_raw %>%
        filter(samples %in% samp_to_use) %>%
        column_to_rownames("samples") %>%
        select(!!prot_to_use) %>%
        # Linearise
        (function(x) 2**x)() %>%
        protpqn() %>%
        # Back to log2
        log2() %>%
        rownames_to_column("samples")
    })
    
    # Combine results from sample types
    bind_rows(per_sampletype)
  }) %>%
    # Combine results from methods
    reduce(function(x, y) left_join(x, y, by = "samples"))
  
  # Reorder rows and columns to be in the same order as the input
  pqn_dat <- pqn_dat[match(data_raw$samples, pqn_dat$samples),
                     match(colnames(data_raw), colnames(pqn_dat))]
}

# Adjusting values by shifting one sample type based on abundance difference of a few key proteins
abund_shift_norm <- function(data_in, metadata, verbose = FALSE) {
  # Get shotgun MS data from proteins in targeted MS (only contains very abundant proteins)
  # that are also in shotgun MS
  d <- add_metadata(data_in, metadata, "sampletype", c("method", "gene"), names_to = "protein")
  
  aq_genes <- d %>%
    filter(method == "PRM") %>%
    # Get gene names
    rowwise() %>%
    mutate(gene = str_split(protein, "_") %>% unlist() %>% pluck(1)) %>%
    ungroup() %>%
    pull(gene) %>%
    unique()
  
  # Normalisation factor as the ratio between DBS and plasma (minus since on log2 scale)
  norm_factor <- d %>%
    filter(method == "DIA", gene %in% aq_genes) %>%
    summarise(med_diff = median(value[sampletype == "DBS"], na.rm = TRUE) -
                median(value[sampletype == "Plasma"], na.rm = TRUE),
              .by = protein) %>%
    pull(med_diff) %>%
    median(na.rm = TRUE)
  
  if (verbose) {
    cat("Abundance shift normalisation factor (DBS - Plasma, log2):", norm_factor)
  }
  
  # Apply shift to DBS values
  data_out <- d %>%
    mutate(value = case_when(sampletype == "DBS" ~ value - norm_factor,
                             TRUE ~ value)) %>%
    pivot_wider(id_cols = samples, names_from = protein, values_from = value)
  
  return(data_out)
}
# Plot the medians of the used assays and the shift
plot_abund_medians <- function(data_in, metadata) {
  d <- add_metadata(data_in, metadata, "sampletype", c("method", "gene"), names_to = "protein")
  
  aq_genes <- d %>%
    filter(method == "PRM") %>%
    rowwise() %>%
    mutate(gene = str_split(protein, "_") %>% unlist() %>% pluck(1)) %>%
    ungroup() %>%
    pull(gene) %>%
    unique()
  
  plt_dat <- d %>%
    filter(method == "DIA", gene %in% aq_genes) %>%
    summarise(med_dbs = median(value[sampletype == "DBS"], na.rm = TRUE),
              med_plasma = median(value[sampletype == "Plasma"], na.rm = TRUE),
              med_diff = med_dbs - med_plasma,
              .by = protein)
  # Median of differences + label for plot
  med_med_diff <- median(plt_dat$med_diff)
  med_med_diff_name <- paste0("Median difference: ", round(med_med_diff, 2))
  # Axis limits based on min and max
  limits <- c(min(c(plt_dat$med_dbs, plt_dat$med_plasma)),
              max(c(plt_dat$med_dbs, plt_dat$med_plasma)))
  
  plt <- ggplot(plt_dat, aes(x = med_plasma, y = med_dbs)) +
    geom_point(size = 2, alpha = .7) +
    # Add line of identity and line at median difference
    geom_abline(slope = 1, intercept = 0, linetype = 2) +
    geom_abline(slope = 1, intercept = med_med_diff, linetype = 3) +
    # Add text about the median difference
    annotate("text",
             x = limits[1] + .7 * diff(limits),
             y = limits[1] + .05 * diff(limits),
             label = med_med_diff_name,
             size = 4.5) +
    labs(x = "Plasma", y = "DBS", linetype = NULL) +
    xlim(limits) + ylim(limits) +
    coord_fixed() +
    plot_theme(13, theme_classic()) +
    theme(legend.position = "inside",
          legend.position.inside = c())
  
  return(plt)
}