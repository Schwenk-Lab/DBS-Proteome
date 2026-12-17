### Functions relating to the differential abundance analysis

# Shift logFCs so that highest peak is at 0 (per method/experiment)
get_logfc_anchors <- function(data_in, metadata) {
  anchors <- data_in %>%
    add_metadata(metadata, sampletype, panel, names_to = "protein") %>%
    mutate(panel = case_when(str_detect(panel, "^PEA") ~ "PEA",
                             str_detect(panel, "^NULISA_INF") ~ "NULISA_INF",
                             str_detect(panel, "^NULISA_CNS") ~ "NULISA_CNS",
                             TRUE ~ panel)) %>%
    summarise(value = median(value, na.rm = TRUE), .by = c(protein, sampletype, panel)) %>%
    pivot_wider(id_cols = c(protein, panel), names_from = sampletype, values_from = value) %>%
    # Get Log2FCs and find tallest peak in each group
    mutate(logFC = DBS - Plasma) %>%
    group_by(panel) %>% nest() %>%
    mutate(anchor = map(data, function(x) {
      ds <- density(x$logFC)
      ds$x[which.max(ds$y)]
    })) %>%
    ungroup() %>%
    unnest(c(data, anchor)) %>%
    select(-Plasma, -DBS)
  
  return(anchors)
}

get_anchor_shift_data <- function(data_in, metadata, logfc_anchors) {
  data_in %>%
    add_metadata(metadata, sampletype, names_to = "protein") %>%
    left_join(logfc_anchors, by = "protein") %>%
    # Subtract anchor from DBS
    mutate(value = case_when(sampletype == "DBS" ~ value - anchor,
                             TRUE ~ value)) %>%
    pivot_wider(id_cols = samples, names_from = protein, values_from = value)
}

# Differential abundance using limma
run_limma <- function(data_in, metadata,
                      cutoffs = c(-1, 1),
                      categs = as.character(seq_along(c(1, cutoffs))),
                      make_plots = FALSE, plot_suffix = "") {
  # cutoffs, where to put cutoffs (on log2 scale)
  # categs, names of the categories (one more than cutoffs)
  # make_plots, logical indicating if limma's SA, MD, and MDS plots should be made (put in the analysis folder)
  # plot_suffix, string with suffix for plot file names if made
  
  if (make_plots) {
    # Save some plots as it runs
    pdf(file = make_filename("analysis", paste0("limma_plots", plot_suffix, ".pdf")),
        width = 8, height = 3, onefile = TRUE)
    par(mfrow = c(1, 3))
  }
  
  # Make input data, separated by method
  res <- data_in %>% add_metadata(metadata, c(sampletype, samplenum), method) %>%
    group_by(method) %>% nest() %>%
    mutate(limma_res = map(data, function(x) {
      d <- pivot_wider(x, id_cols = c(samples, sampletype ,samplenum))
      
      sampletype <- factor(d$sampletype, levels = c("Plasma", "DBS"))
      samplenum <- factor(d$samplenum)
      
      dmat <- model.matrix(~ sampletype + samplenum)
      
      dat <- d %>% column_to_rownames("samples") %>%
        select(-sampletype, -samplenum) %>%
        t() %>% as.data.frame()
      
      # Array weighing to account for differences in variance between sampletype groups
      dmat_aw <- model.matrix(~ sampletype)
      aw <- arrayWeights(dat, design = dmat_aw)
      
      # Fit linear model, then apply empirical Bayes procedure
      lmf <- lmFit(dat, design = dmat, weights = aw) %>% eBayes(trend = TRUE, robust = TRUE)
      
      # Get p-values for all proteins
      p <- topTable(lmf, coef = "sampletypeDBS", number = ncol(data_in),
                    adjust.method = "fdr") %>%
        rownames_to_column("name") %>%
        rename(average_value = AveExpr, p = P.Value, adj_p = adj.P.Val) %>%
        left_join(metadata$prot_info %>% select(protein, method), by = c("name" = "protein")) %>%
        as_tibble()
      
      if (make_plots) {
        plotSA(lmf, main = method)
        plotMD(lmf, main = method)
        plotMDS(lmf, main = method)
      }
      
      return(p)
    })) %>%
    pull(limma_res) %>%
    bind_rows()
  
  if (make_plots) {
    dev.off()
  }
  
  # Add categories based on cutoffs
  res <- res %>%
    mutate(category = as.character(symnum(logFC, cutpoints = c(-Inf, cutoffs, Inf),
                                          symbols = categs))) %>%
    mutate(category = factor(category, levels = categs))
  
  return(list(results = res,
              cutoffs = cutoffs,
              categs = categs))
}

# Categories based on logfc distribution
get_logfc_categs <- function(da_in,
                             cutoffs = c(-1, 1),
                             categs = as.character(seq_along(c(1, cutoffs)))) {
  # da_in, results of differentail abundance analysis
  # cutoffs, where to put cutoffs (on log2 scale)
  # categs, names of the categories (one more than cutoffs)
  
  # Find anchor for each method and shift FCs
  da <- da_in %>%
    mutate(category = as.character(symnum(logFC, cutpoints = c(-Inf, cutoffs, Inf),
                                          symbols = categs))) %>%
    mutate(category = factor(category, levels = categs))
  
  return(list(results = da,
              cutoffs = cutoffs,
              categs = categs))
}

# Density and volcano plots for the da analysis
make_dens_volc_plot <- function(da_in, metadata) {
  dens <- plot_logfc_categs(da_in, n = 1024, fill = TRUE, labels = TRUE,
                            symm_x = 0, fill_col = c("#a6cee3", "grey90", "#FB9A99"),
                            labels_x = c(-10, 0, 10), labels_y = c(.1, .25, .1)) +
    # Remove space between density and x axis
    scale_y_continuous(expand = expansion(mult = c(0, .05))) +
    plot_theme(12, theme_classic()) +
    theme(axis.title.x = element_blank())
  
  volc <- da_in$results %>%
    make_volcano_plot(logFC, adj_p, col_by = category,
                      col_scale = scale_colour_manual(
                        values = c("#A6CEE3", "#D9D9D9", "#FB9A99") %>%
                          setNames(levels(da_in$results$category))
                      )) +
    # Add names of some proteins at the extremes
    geom_text_repel(aes(x = logFC, y = -log10(p), label = gene),
                    data = slice_max(da_in$results, logFC, n = 3) %>%
                      left_join(metadata$prot_info %>% select(name = protein, gene), by = "name")) +
    geom_text_repel(aes(x = logFC, y = -log10(p), label = gene),
                    data = slice_min(da_in$results, logFC, n = 3) %>%
                      left_join(metadata$prot_info %>% select(name = protein, gene), by = "name"),
                    nudge_x = -.5) +
    geom_vline(xintercept = 0, linetype = 3) +
    labs(x = "Log2(fold change)", y = "-Log10(adjusted p-value)") +
    plot_theme(12, theme_classic()) +
    theme(legend.position = "none")
  
  # Use the same limits for the two plots
  # dens_xlim <- ggplot_build(dens)@layout$panel_params[[1]]$x.range
  # volc <- volc + xlim(dens_xlim)
  volc_xlim <- ggplot_build(volc)@layout$panel_params[[1]]$x.range
  # dens <- dens + xlim(volc_xlim)
  
  # Change scale expansion since geom_density and geom_point seem to use different defaults
  dens / volc & scale_x_continuous(limits = volc_xlim, expand = expansion(mult = .01))
}

# Little helper to very roughly approximate the y position of a density curve for a given x
get_density_y <- function(dens, x) {
  sapply(x, function(x_in) {
    before_x <- which(dens$x < x_in)
    mean(dens$y[c(max(before_x), max(before_x) + 1)])
  })
}

# Make plot visualising logFC categories
plot_logfc_categs <- function(da_in, bw = "nrd0", n = 512, symm_x = NULL,
                              fill = FALSE, fill_col = NULL,
                              labels = TRUE, labels_x = NULL,
                              labels_y = NULL, labels_size = 4) {
  # da_in, results of DA analysis with anchor-shifted logFC, cutoffs, and category names
  # bw, bandwidth smoothing argument for `density()`
  # n, number of points to use for the density curve (might make the vertical lines align more with the colours)
  # symm_x, value of x around which to make the x axis symmetric. Ignored if NULL
  # fill, character specifying colouring of modes. "none" for no colours (default),
  # fill_col, character vector with colours to use for colouring, applied from left to right in the plot.
  # If NULL, RColorBrewer "Pastel1" is used
  # labels, whether labels should be used (taken from the names of the 'categs' element in da_in)
  # labels_x, labels_y, vectors of x and y positions of labels. Vectors of length 1 are recycled
  # labels_size, value for the size argument of geom_label
  
  # Use a precomputed density curve
  dens <- density(da_in$results$logFC, bw = bw, n = n)
  plt_dat <- tibble(x = dens$x, y = dens$y)
  line_dat <- tibble(x = da_in$cutoffs, xend = x,
                     y = 0, yend = get_density_y(dens, da_in$cutoffs))
  
  # Split data at thresholds to draw a curve at a time if necessary
  plt_dat <- mutate(plt_dat, split = cut(x, breaks = c(-Inf, da_in$cutoffs, Inf)))
  
  if (fill) {
    # If no colours are provided, use ColorBrewer Pastel1 as default
    if (is.null(fill_col)) {
      fill_col <- RColorBrewer::brewer.pal(9, "Pastel1")[1:nrow(plt_dat)]
    }
    
    # To not get gaps between filled segments, first draw the full curve,
    # then draw over with a segment removed, then with another removed, etc
    splits <- unique(plt_dat[["split"]])
    splits <- sapply(seq_along(splits), function(i) splits[seq(i, length(splits))])
    plt_dat_list <- lapply(splits, function(spl) {
      plt_dat %>% filter(split %in% spl)
    })
    
    plt <- ggplot() +
      # Draw the density of each segment separately, include index to add labels and colours
      mapply(function(dat, id) {
        geom_density(aes(x = x, y = y), data = dat, stat = "identity", fill = fill_col[id])
        
      }, plt_dat_list, 1:length(plt_dat_list), SIMPLIFY = FALSE)
    
  } else {
    plt <- ggplot() +
      geom_density(data = plt_dat, mapping = aes(x = x, y = y), stat = "identity") +
      geom_segment(data = line_dat, mapping = aes(x = x, xend = xend, y = y, yend = yend),
                   linetype = 3)
  }
  
  if (labels) {
    # Put in middle of each segment or use provided x coordinates
    lab_dat <- plt_dat %>%
      mutate(lbl = as.character(symnum(x, c(-Inf, da_in$cutoffs, Inf), da_in$categs))) %>%
      mutate(labx = ((max(x) - min(x)) / 2) + min(x), .by = split) %>%
      distinct(labx, lbl)
    
    if (!is.null(labels_x)) {
      lab_dat$labx <- labels_x
    }
    # Use provided y coordinates or 0
    lab_dat[["laby"]] <- if (!is.null(labels_y)) labels_y else 0
    
    if (fill) {
      plt <- plt +
        geom_label(aes(x = labx, y = laby, label = lbl, colour = lbl), data = lab_dat,
                   size = labels_size, text.colour = 1, linewidth = .8, show.legend = FALSE) +
        scale_colour_manual(values = fill_col[1:nrow(lab_dat)] %>% setNames(lab_dat$lbl))
    } else {
      plt <- plt +
        geom_label(aes(x = labx, y = laby, label = lbl), data = lab_dat,
                   size = labels_size, text.colour = 1, linewidth = .8, show.legend = FALSE)
    }
  }
  
  plt <- plt +
    geom_segment(data = line_dat, mapping = aes(x = x, xend = xend, y = y, yend = yend),
                 linetype = 3) +
    labs(x = "Log2(fold change)", y = "Density", linetype = NULL) +
    plot_theme(12, theme_classic())
  
  if (is.numeric(symm_x)) {
    plt <- plt + scale_x_continuous(limits = center_limits(around = symm_x))
  }
  
  return(plt)
}

# compare logFC across methods
plot_logfc <- function(p, by = "method") {
  ggplot(p, aes(x = logFC, y = .data[[by]])) +
    geom_density_ridges(alpha = .5) +
    geom_vline(xintercept = 0, linetype = 2) +
    labs(x = "log2(FC)", y = "Platform") +
    theme_classic()
}

# Table looking at logfc categories in different HPA clusters
make_cluster_table <- function(data_in, metadata, da_anchor_in) {
  # data_in, data to calculate correlations on
  # da_anchor_in, anchored da results
  
  # Make the blood cell clusters less detailed by merging clusters with the same kinds of cells
  metadata$prot_info <- metadata$prot_info %>%
    mutate(blood_expression_cluster = str_extract(blood_expression_cluster, "(?<=: ).+(?= - )")) %>%
    mutate(blood_expression_cluster = case_when(
      str_detect(blood_expression_cluster, "^T-") ~ "T-cells",
      str_detect(blood_expression_cluster, "Dendritic|DCs") ~ "Dendritic cells",
      TRUE ~ blood_expression_cluster
    ))
  # 
  # IQRs per sample type
  iqr_stype <- data_in %>%
    add_metadata(metadata, sampletype, names_to = "protein") %>%
    summarise(iqr = IQR(value, na.rm = TRUE), .by = c(sampletype, protein)) %>%
    pivot_wider(id_cols = protein, names_from = sampletype, values_from = iqr, names_prefix = "iqr_")
  
  # Correlations between sample types
  cor_stype <- compute_sampletype_corrs(data_in, metadata)
  
  # Overall correlations
  # Make a big df with all correlations between all proteins
  cor_include <- metadata$prot_info %>%
    filter(protein %in% colnames(data_in)) %>%
    pull(protein)
  
  cor_all <- data_in %>%
    left_join(metadata$samp_info %>% select(samples, sampletype), by = "samples") %>%
    select(samples, sampletype, !!cor_include) %>%
    group_by(sampletype) %>% nest() %>%
    mutate(cr = map(data, function(x) {
      x %>% column_to_rownames("samples") %>%
        cor(use = "pairwise.complete.obs", method = "spearman") %>%
        as.data.frame() %>%
        # Convert to long format and keep only one triangle of the symmetric matrix
        rownames_to_column("protein1") %>%
        pivot_longer(-protein1, names_to = "protein2", values_to = "corr") %>%
        # Make labels with protein 1 and protein 2 to remove redundant ones
        rowwise() %>%
        mutate(proteins = paste(sort(c(protein1, protein2)), collapse = "_._._")) %>%
        ungroup() %>%
        # Remove correlation with itself (always 1)
        filter(protein1 != protein2) %>%
        distinct(proteins, .keep_all = TRUE) %>%
        select(-proteins)
    })) %>% select(-data)
  
  cor_tbl <- metadata$prot_info %>%
    filter(protein %in% colnames(data_in)) %>%
    select(protein, contains("secret"), contains("cluster")) %>%
    pivot_longer(-protein, names_to = "category", values_to = "cluster") %>%
    mutate(sampletype = "Plasma")
  
  # Make one per sample type (by nesting)
  cor_tbl <- bind_rows(cor_tbl, cor_tbl %>% mutate(sampletype = "DBS"))
  # Add rows with NA for each to house the overviews
  cor_tbl <- bind_rows(
    cor_tbl %>% mutate(cluster = case_when(is.na(cluster) ~ "No category", TRUE ~ cluster)),
    cor_tbl %>% filter(is.na(cluster)) %>% distinct(category, cluster, sampletype) %>%
      mutate(protein = NA)
  )
  
  cor_tbl <- group_by(cor_tbl, sampletype, category, cluster) %>% nest() %>%
    # Calculate medians and MADs of correlations per category and cluster (and overall)
    mutate(median_corr = map(data, function(x) {
      stype <- sampletype
      
      if (is.na(cluster)) {
        # If NA cluster, get the overall correlation for the whole category
        prots <- intersect(
          colnames(data_in),
          metadata$prot_info %>%
            # filter(!is.na(get(category))) %>%
            pull(protein)
        )
        
        # Get median correlation for all proteins in the category
        cors <- cor_all %>%
          filter(sampletype == stype) %>%
          pull(cr) %>%
          pluck(1) %>%
          filter(protein1 %in% prots & protein2 %in% prots) %>%
          pull(corr)
        
      } else {
        # If a cluster, look at only those proteins
        prots <- intersect(colnames(data_in), x$protein)
        
        # No proteins left after filtering
        if (length(prots) < 2) return(NA)
        
        cors <- cor_all %>%
          filter(sampletype == stype) %>%
          pull(cr) %>%
          pluck(1) %>%
          filter(protein1 %in% prots & protein2 %in% prots) %>%
          pull(corr)
        
      }
      
      cor_med <- median(cors)
      cor_mad <- mad(cors)
      cor_out <- data.frame(cor_med = cor_med, cor_mad = cor_mad)
      
      return(cor_out)
    })) %>%
    ungroup() %>%
    select(-data) %>%
    unnest(median_corr) %>%
    pivot_wider(id_cols = c(category, cluster), names_from = sampletype,
                values_from = c(cor_med, cor_mad)) %>%
    # The NA clusters are for the whole category
    mutate(cluster = case_when(is.na(cluster) ~ "All", TRUE ~ cluster)) %>%
    # mutate(cluster = str_remove(cluster, "Cluster \\d+: ")) %>%
    rename_with(function(x) {
      str_remove(x, "cor") %>%
        str_replace("med", "Correlation median ") %>%
        str_replace("mad", "Correlation MAD ") %>%
        str_replace_all("_", " ") %>%
        trimws()
    })
  
  # The table
  
  # # If results use logFC, rename columns to median_diff (only used to check direction)
  # if ("logFC" %in% colnames(p_abd)) p_abd <- rename(p_abd, median_diff = logFC)
  
  tbl_out <- metadata$prot_info %>%
    filter(protein %in% colnames(data_in)) %>%
    select(protein, contains("secr"), contains("clust")) %>%
    pivot_longer(-protein, names_to = "category", values_to = "cluster") %>%
    # Add IQRs, correlations
    left_join(iqr_stype, by = "protein") %>%
    left_join(cor_stype, by = "protein") %>%
    mutate(cluster = case_when(is.na(cluster) ~ "No category", TRUE ~ cluster)) %>%
    # Categorise fold-change based on mode cutoffs
    left_join(da_anchor_in$results %>% select(protein = name, fc_categ = category), by = "protein") %>%
    # Order clusters by number
    mutate(clust_num = as.numeric(str_extract(cluster, "\\d+"))) %>%
    arrange(category, clust_num) %>%
    select(-clust_num)
  
  # Calculate median overall correlations and IQRs before the cluster medians
  med_corr_all <- tbl_out %>%
    summarise(`Correlation sampletypes` = median(corr, na.rm = TRUE),
              `Correlation MAD` = mad(corr, na.rm = TRUE),
              .by = category)
  med_iqr_all <- tbl_out %>%
    summarise(`IQR plasma` = median(iqr_Plasma),
              `IQR DBS` = median(iqr_DBS),
              .by = category)
  
  tbl_out <- tbl_out %>%
    # Count up and down per category and cluster
    summarise( N = n(),
               `N Higher in DBS` = sum(fc_categ == "Higher in DBS"),
               `N Similar levels` = sum(fc_categ == "Similar levels"),
               `N Higher in plasma` = sum(fc_categ == "Higher in plasma"),
               `IQR plasma` = median(iqr_Plasma),
               `IQR DBS` = median(iqr_DBS),
               `Correlation sampletypes` = median(corr, na.rm = TRUE),
               `Correlation MAD` = mad(corr, na.rm = TRUE),
               .by = c(category, cluster))
  
  # Add the total for each category
  tbl_out <- bind_rows(tbl_out,
                       tbl_out %>% summarise( N = sum(N),
                                              `N Higher in DBS` = sum(`N Higher in DBS`),
                                              `N Similar levels` = sum(`N Similar levels`),
                                              `N Higher in plasma` = sum(`N Higher in plasma`),
                                              .by = category) %>%
                         left_join(med_iqr_all, by = "category") %>%
                         left_join(med_corr_all, by = "category")) %>%
    mutate(cluster = case_when(is.na(cluster) ~ "All", TRUE ~ cluster)) %>%
    arrange(category) %>%
    # Add overall correlations
    left_join(cor_tbl, by = c("category", "cluster"))
  
  return(tbl_out)
  
}

make_cluster_plot <- function(cluster_table) {
  cluster_table %>%
    select(-contains("PQN")) %>%
    # Calculate percent per cluster
    mutate(`Similar levels` = `N Similar levels` / N * 100,
           `Higher in DBS` = `N Higher in DBS` / N * 100,
           `Higher in plasma` = `N Higher in plasma` / N * 100) %>%
    select(-starts_with("N ", ignore.case = FALSE)) %>%
    # For the plot only show those with more than 10 proteins
    filter(N > 10) %>%
    pivot_longer(cols = -c(category, cluster)) %>%
    # Order categories a bit
    mutate(category = factor(category,
                             levels = c("secretome_location", "secretome_function",
                                        "blood_expression_cluster", "brain_expression_cluster",
                                        "cell_line_expression_cluster", "single_cell_expression_cluster",
                                        "tissue_expression_cluster"))) %>%
    arrange(category) %>% group_by(category) %>% nest() %>%
    mutate(plt = map(data, function(categ) {
      # Order bars by percent higher in DBS
      bar_order <- categ %>%
        filter(name == "Higher in DBS") %>%
        arrange(value) %>%
        pull(cluster) %>%
        unique()
      
      # Set orders of clusters
      plt_dat <- categ %>%
        mutate(cluster = factor(cluster, levels = bar_order))
      # Name for y axis
      
      categ_name <- str_to_sentence(str_replace_all(category, "_", " "))
      
      # Barplot
      barplt <- plt_dat %>%
        # Legend breaks and actual values ordered in opposite way to have both in the same direction in plot and legend
        mutate(name = factor(name, levels = rev(c("Higher in DBS", "Similar levels", "Higher in plasma")))) %>%
        filter(str_detect(name, "Higher|Similar"), cluster != "All") %>%
        ggplot(aes(x = value, y = cluster, fill = name)) +
        geom_col(position = position_stack()) +
        scale_fill_manual(values = c("Higher in DBS" = "#FB9A99",
                                     "Higher in plasma" = "#A6CEE3",
                                     "Similar levels" = "#D9D9D9"),
                          breaks = c("Higher in DBS", "Similar levels", "Higher in plasma")) +
        labs(x = "Percent", y = categ_name, fill = NULL) +
        theme_classic() +
        theme(panel.grid.major.x = element_line(colour = "grey85"))
      
      # Correlation plot
      # Reshape the correlation part of the table for plotting
      corplt <- plt_dat %>%
        filter(str_detect(name, "Correlation"), cluster != "All") %>%
        # Get one column for sample type, one for median and one for MAD
        mutate(sampletype = case_when(str_detect(name, "Plasma") ~ "Plasma",
                                      str_detect(name, "DBS") ~ "DBS",
                                      TRUE ~ "Between\nsample types")) %>%
        mutate(sampletype = factor(sampletype, levels = c("Between\nsample types", "Plasma", "DBS"))) %>%
        mutate(name = case_when(str_detect(name, "MAD") ~ "MAD",
                                TRUE ~ "Median")) %>%
        filter(!is.na(value)) %>%
        pivot_wider(id_cols = c(cluster, sampletype)) %>%
        # Plot with dot + mad up and down
        ggplot() +
        # Manually add grid lines between clusters
        geom_hline(yintercept = seq(1.5, length(unique(plt_dat$cluster)), by = 1),
                   linetype = 1, colour = "grey85") +
        geom_point(aes(x = Median, y = cluster, colour = sampletype), size = 1.3,
                   shape = 21, position = position_dodge(width = .8, orientation = "y")) +
        geom_segment(aes(x = Median - MAD, xend = Median + MAD, y = cluster, colour = sampletype),
                     position = position_dodge(width = .8, orientation = "y")) +
        scale_colour_manual(values = c("DBS" = "#FB9A99", "Plasma" = "#A6CEE3",
                                       "Between\nsample types" = "#1B9E77")) +
        labs(x = "Correlation", y = NULL, colour = NULL) +
        # Since the MAD bars may extend outside the limits if using xlim = c(-1, 1)
        # set limits using coord_cartesian
        coord_cartesian(xlim = c(-1, 1)) +
        theme_bw() +
        theme(axis.text.y = element_blank(),
              panel.grid.major.y = element_blank())
      
      # Plot showing the numbers of proteins in each cluster
      numplt <- plt_dat %>%
        filter(name == "N", cluster != "All") %>%
        ggplot(aes(x = 0, y = cluster, label = value)) +
        geom_text() +
        labs(x = "N proteins") +
        theme_void() +
        theme(axis.title.x = element_text())
      
      barplt + corplt + numplt +
        plot_layout(guides = "collect", widths = c(1, 1, .3))
    })) %>%
    pull(plt)
  
}