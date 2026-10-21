### Functions for WGCNA

# Run WGCNA per sampletype
run_wgcna <- function(data_in, metadata) {
  data_in %>% remove_repl(metadata) %>%
    add_metadata(metadata, sampletype, long_out = FALSE) %>%
    group_by(sampletype) %>% nest() %>%
    # Estimate power for analysis
    mutate(pwr = map(data, function(x) {
      x %>% column_to_rownames("samples") %>%
        pickSoftThreshold(dataIsExpr = TRUE, verbose = 0)
    })) %>%
    # Run WGCNA with recommended power
    mutate(wgcna = map2(data, pwr, function(x, y) {
      wgcna <- x %>% column_to_rownames("samples") %>%
        blockwiseModules(power = y$powerEstimate, corType = "bicor",
                         saveTOMs = FALSE, verbose = 0)
      # Assign numbers to the modules to use instead of the colours
      # Take them in the order of size, apart from grey which is always module 0
      colrs <- names(sort(table(wgcna$colors), decreasing = TRUE))
      colrs <- colrs[-which(colrs == "grey")]
      
      wgcna$colors <- tibble(protein = names(wgcna$colors),
                             col = wgcna$colors,
                             num = as.integer(factor(col, levels = c("grey", colrs))) - 1,
                             # Name module eigengenes MXN, X = P for plasma or D for DBS, N is module number
                             me_name = paste0("M", ifelse(sampletype == "Plasma", "P", "D"), num))
      # Rename MEs (colnames in ME df)
      old_cn <- colnames(wgcna$MEs) %>% str_remove("^ME")
      new_cn <- wgcna$colors %>% distinct(col, me_name)
      new_cn <- new_cn[match(old_cn, new_cn$col), "me_name", drop = TRUE]
      colnames(wgcna$MEs) <- new_cn
      # Reorder
      wgcna$MEs <- wgcna$MEs[, wgcna$colors %>% distinct(num, me_name) %>% arrange(num) %>% pull(me_name)]
      # Set same order in colr df
      wgcna$colors$me_name <- factor(wgcna$colors$me_name, levels = colnames(wgcna$MEs))
      
      return(wgcna)
    })) %>%
    select(-data)
}
# Plot the powers
plot_wgcna_power <- function(wgcna_in) {
  wgcna_in %>%
    mutate(plt = map(pwr, function(x) {
      x$fitIndices %>% rename_with(tolower) %>%
        dplyr::select(1, 2, 5:7) %>%
        pivot_longer(cols = -power) %>%
        ggplot(aes(x = power, y = value)) +
        geom_point() + geom_line(aes(group = name)) +
        geom_vline(xintercept = x$powerEstimate, colour = "red", linetype = "dotted") +
        facet_wrap(~ name, scales = "free_y") +
        labs(title = sampletype) +
        plot_theme(13, theme_classic())
    })) %>%
    ungroup() %>%
    pull(plt)
}
# Plot just the trees
plot_wgcna_dendro <- function(wgcna_in) {
  wgcna_in %>%
    # Plotted in base R so just walk to only get the plot
    mutate(plt = walk(wgcna, function(x) {
      plotDendroAndColors(dendro = x$dendrograms[[1]], colors = x$colors$col,
                          main = sampletype, dendroLabels = FALSE)
    }))
  
  NULL
}
# ME adjacency metrix
plot_wgcna_me_adjacency <- function(wgcna_in, type = c("adj", "cor"),
                                    layout = "full", col_scale = NULL,
                                    cluster = TRUE,
                                    between_sampletypes = FALSE,
                                    ...) {
  # type, character specifying what to plot ("adj" for adjacency, "cor" for correlation)
  # layout, character for layout given to gghm. If vector of length two, will be applied in order to
  # the two sample types
  # col_scale, colour scale for gghm. If NULL, uses viridis for adjacency and a red-blue-ish scale for correlations
  # cluster, logical indicating if rows and columns should be clustered
  # between_sampletypes, logical indicating if adjacency/correlation between the sample types MEs
  # should be plotted instead. If TRUE, layout only uses the first element
  # ..., named arguments for gghm (apart from layout, col_scale, and cluster_rows, cluster_cols)
  
  if (is.null(col_scale)) {
    if (grepl("^adj", type[1], ignore.case = TRUE)) {
      col_scale <- scale_fill_viridis_c(limits = c(0, 1))
      
    } else if (grepl("^cor", type[1], ignore.case = TRUE)) {
      col_scale <- scale_fill_gradient2(high = "sienna2", mid = "white", low = "skyblue2",
                                        limits = c(-1, 1))
      
    }
  }
  
  plt_list <- wgcna %>%
    # Ungroup so imap doesn't restart indices in each element
    ungroup() %>%
    mutate(plt = imap(wgcna, function(x, i) {
      
      if (!between_sampletypes) {
        cors <- cor(x$MEs, method = "spearman")
        
        if (grepl("^adj", type[1], ignore.case = TRUE)) {
          # Convert to adjacency
          cors <- (cors + 1) / 2
        }
        
        if (length(layout) < 2) {
          layout <- rep(layout, 2)
        }
        
        plt <- gghm(cors, layout = layout[[i]],
                    col_scale = col_scale, 
                    cluster_rows = cluster, cluster_cols = cluster,
                    ... = ...)
        return(plt)
        
      } else {
        # If plotting between sample types, just return the MEs
        return(x$MEs)
      }
      
    })) %>% select(sampletype, plt)
  
  if (!between_sampletypes) {
    # Make named output list of plots
    plt_list <- deframe(plt_list)
    
  } else {
    # Make bewteen sampletypes plot
    plt_list <- pull(plt_list, plt) %>% bind_cols()
    cors <- cor(plt_list %>% select(starts_with("MP")),
                plt_list %>% select(starts_with("MD")),
                method = "spearman")
    
    if (grepl("^adj", type[1], ignore.case = TRUE)) {
      # Convert to adjacency
      cors <- (cors + 1) / 2
    }
    
    plt_list <- gghm(cors, layout = layout[[1]],
                     col_scale = col_scale,
                     cluster_rows = cluster, cluster_cols = cluster,
                     ... = ...)
  }
  
  return(plt_list)
}

# Compute WGCNA module quality and preservation metrics
# little helper to match modules from full data and modulePreservation
match_modules <- function(countTable, df, column) {
  # countTable, countTable output from overlapTable
  # df, data frame from modulePreservation containing the scores of interest
  # column, name of column to extract
  
  sapply(colnames(countTable), function(mod) {
    # Get Z summary for best matching module
    best_match <- rownames(countTable)[which.max(countTable[, mod])]
    
    c(match = best_match,
      score = df[best_match, column])
  })
}
get_wgcna_preservation <- function(data_in, metadata, wgcna, spl = .5, n_perm = 100) {
  # spl, proportion of samples to use for training
  # n_perm, number of permutations for the permutation testing
  
  data_in %>% remove_repl(metadata) %>%
    add_metadata(metadata, sampletype, long_out = FALSE) %>%
    group_by(sampletype) %>% nest() %>%
    mutate(mp = map(data, function(x) {
      x <- column_to_rownames(x, "samples")
      st <- sampletype
      
      # Split data to make reference modules and test their stability in independent data
      set.seed(123)
      ref_id <- sample(1:nrow(x), ceiling(spl * nrow(x)), replace = FALSE)
      test_id <- setdiff(1:nrow(x), ref_id)
      
      ref_dat <- x[ref_id, ]
      test_dat <- x[test_id, ]
      
      # Reference wgcna
      pwr <- pickSoftThreshold(ref_dat, dataIsExpr = TRUE)$powerEstimate
      ref_wgcna <- blockwiseModules(ref_dat, power = pwr, corType = "bicor", saveTOMs = FALSE)
      
      mp <- modulePreservation(
        list(ref = list(data = ref_dat),
             test = list(data = test_dat)),
        multiColor = list(ref = ref_wgcna$colors),
        nPermutations = n_perm, corFnc = "bicor", dataIsExpr = TRUE
      )
      
      return(list(qual_obs = mp$quality$observed$ref.ref$inColumnsAlsoPresentIn.test,
                  qual_z = mp$quality$Z$ref.ref$inColumnsAlsoPresentIn.test,
                  pres_obs = mp$preservation$observed$ref.ref$inColumnsAlsoPresentIn.test,
                  pres_z = mp$preservation$Z$ref.ref$inColumnsAlsoPresentIn.test,
                  colors = ref_wgcna$colors))
      
    })) %>%
    select(-data) %>%
    # Compare module contents to find closest related ones and get metrics
    left_join(select(wgcna, sampletype, wgcna), by = "sampletype") %>%
    mutate(z = map2(wgcna, mp, function(wgcna_full, mod_pres) {
      counts <- overlapTable(mod_pres$colors,
                             wgcna_full$colors$col %>%
                               setNames(wgcna_full$colors$protein))$countTable
      # Get Z summary metrics and median ranks for quality and preservation
      z_qual <- match_modules(counts, mod_pres$qual_z, "Zsummary.qual")
      z_pres <- match_modules(counts, mod_pres$pres_z, "Zsummary.pres")
      rank_qual <- match_modules(counts, mod_pres$qual_obs, "medianRank.qual")
      rank_pres <- match_modules(counts, mod_pres$pres_obs, "medianRank.pres")
      
      df_out <- wgcna_full$colors %>%
        distinct(col, me_name) %>%
        arrange(me_name) %>%
        mutate(mp_match = z_qual["match", col],
               z_qual = as.numeric(z_qual["score", col]),
               median_rank_qual = as.numeric(rank_qual["score", col]),
               z_pres = as.numeric(z_pres["score", col]),
               median_rank_pres = as.numeric(rank_pres["score", col]))
    })) %>%
    # Also keep an overview of the overlap
    mutate(overlap = map2(wgcna, mp, function(wgcna_full, mod_pres) {
      overlapTable(mod_pres$colors,
                   wgcna_full$colors$col %>%
                     setNames(wgcna_full$colors$protein))$countTable
    })) %>%
    select(sampletype, mp, z, overlap)
  
}

plot_wgcna_preservation <- function(wgcna_pres) {
  # Get min and max of the z summaries to use the same axis limits for the different sample types
  z_qual <- sapply(wgcna_pres$z, function(x) c(min(x$z_qual), max(x$z_qual)))
  z_pres <- sapply(wgcna_pres$z, function(x) c(min(x$z_pres), max(x$z_pres)))
  
  plts <- wgcna_pres %>%
    group_by(sampletype) %>%
    mutate(plt_qual = map(z, function(x) {
      x %>% select(me_name, z_qual, median_rank_qual) %>%
        ggplot(aes(x = median_rank_qual, y = z_qual)) +
        geom_point(colour = switch(as.character(sampletype), "DBS" = "#FB9A99", "Plasma" = "#A6CEE3"),
                   size = 2) +
        geom_text_repel(aes(label = me_name), max.overlaps = nrow(x)) +
        geom_hline(yintercept = c(2, 10), linetype = 3) +
        scale_x_reverse() +
        ylim(min(c(0, z_qual)), max(z_qual)) +
        labs(x = "Median rank, quality", y = parse(text = "'Module quality '*Z[summary]"),
             title = sampletype) +
        plot_theme(12, theme_classic())
      
    })) %>%
    mutate(plt_pres = map(z, function(x) {
      x %>% select(me_name, z_pres, median_rank_pres) %>%
        ggplot(aes(x = median_rank_pres, y = z_pres)) +
        geom_point(colour = switch(as.character(sampletype), "DBS" = "#FB9A99", "Plasma" = "#A6CEE3"),
                   size = 2) +
        geom_text_repel(aes(label = me_name), max.overlaps = nrow(x)) +
        geom_hline(yintercept = c(2, 10), linetype = 3) +
        scale_x_reverse() +
        ylim(min(c(0, z_pres)), max(z_pres)) +
        labs(x = "Median rank, preservation", y = parse(text = "'Module preservation '*Z[summary]"),
             title = sampletype) +
        plot_theme(12, theme_classic())
    })) %>%
    select(sampletype, plt_qual, plt_pres)
  
  list(quality = wrap_plots(plts$plt_qual, axis_titles = "collect"),
       preservation = wrap_plots(plts$plt_pres, axis_titles = "collect"))
}

# Alluvial plot to compare module contents (assays) between sample types
plot_wgcna_alluvial <- function(wgcna_in) {
  plt_dat <- wgcna_in %>%
    # Combine cluster assignments into one df
    mutate(colr = map(wgcna, function(x) {
      mutate(x$colors, sampletype = sampletype)
    })) %>% ungroup() %>%
    pull(colr) %>%
    bind_rows() %>%
    mutate(sampletype = factor(sampletype, levels = c("Plasma", "DBS")))
  # Match modules to colours
  col_scale <- distinct(plt_dat, me_name, col)
  col_scale <- col_scale$col %>% setNames(col_scale$me_name)
  
  plt <- ggplot(plt_dat, aes(x = sampletype, stratum = me_name,
                             alluvium = protein, fill = me_name)) +
    geom_flow(show.legend = FALSE) +
    geom_stratum(show.legend = FALSE) +
    geom_text(stat = "stratum", aes(label = after_stat(stratum))) +
    scale_fill_manual(values = col_scale) +
    scale_x_discrete(expand = expansion(mult = .3)) +
    scale_y_continuous(expand = expansion(mult = .05)) +
    labs(x = NULL, y = "Number of assays") +
    plot_theme(12, theme_classic()) +
    theme(axis.line.x = element_blank(),
          axis.ticks.x = element_blank())
  
  return(plt)
}

# Heatmap of hpa cluster proportions in modules
plot_wgcna_hpa_hm <- function(wgcna_in, metadata, category = "secretome_location",
                              plot_percent = TRUE, write_labels = FALSE,
                              label_digits = 1, flip = TRUE,
                              col_scale = scale_fill_gradientn(colours = c("white", "#53C8E9", "#0080C7"),
                                                               name = "Percent", limits = c(0, 100)),
                              sec_axis = TRUE, p_df = NULL, only_signif = FALSE, ...) {
  # plot_percent, logical, if TRUE the cells are filled with percent, if FALSE n
  # write_labels, logical indicating if labels should be written
  # flip, logical indicating if x and y should be flipped (default: x is modules, y is hpa cluster)
  # sec_axis, logical indicating if another axis should be added for HPA clusters
  # p_df, optional long format data frame unnested cluster p-values (adjusted)
  # from the test_wgcna_hpa function
  # only_signif, logical indicating if only HPA clusters with >= 1 significant p-value should be included
  # ..., extra arguments to gghm()
  
  # Combine related HPA clusters for less clutter
  metadata$prot_info <- metadata$prot_info %>%
    mutate(across(contains("cluster"), function(x) {
      str_extract(x, "(?<=: ).+(?= - )")
    })) %>%
    # Further group blood cell categories
    mutate(blood_expression_cluster = case_when(
      str_detect(blood_expression_cluster, "^T-") ~ "T-cells",
      str_detect(blood_expression_cluster, "Dendritic|DCs") ~ "Dendritic cells",
      TRUE ~ blood_expression_cluster
    ))
  
  fill_name <- ifelse(plot_percent, "percent", "n")
  xy_name <- c("hpa_cluster", "me_name")
  if (flip) {xy_name <- rev(xy_name)}
  
  plt_dat <- wgcna_in %>%
    mutate(plt_dat = map(wgcna, function(x) {
      # Add HPA cluster assignments
      x$colors %>%
        left_join(metadata$prot_info %>% select(protein, hpa_cluster = !!category, gene),
                  by = "protein") %>%
        # Unique proteins
        distinct(gene, me_name, .keep_all = TRUE) %>%
        count(me_name, hpa_cluster) %>%
        mutate(hpa_cluster = if_else(is.na(hpa_cluster), "No cluster", hpa_cluster)) %>%
        mutate(percent = n / sum(n) * 100, .by = me_name) %>%
        # Add percentage and fill in zero counts (NA) with 0
        complete(me_name, hpa_cluster, fill = list(n = 0, percent = 0))
      
    })) %>%
    pull(plt_dat) %>%
    bind_rows() %>%
    # Make wide format for plotting
    pivot_wider(id_cols = xy_name[2], names_from = !!xy_name[1], values_from = !!fill_name) %>%
    column_to_rownames(xy_name[2])
  
  # Put the "No cluster" at the end
  if (flip) {
    row_order <- rownames(plt_dat)
    row_order <- row_order[-which(row_order == "No cluster")]
    row_order <- append(row_order, "No cluster")
    plt_dat <- plt_dat[row_order, ]
  } else {
    col_order <- colnames(plt_dat)
    col_order <- col_order[-which(col_order == "No cluster")]
    col_order <- append(col_order, "No cluster")
    plt_dat <- plt_dat[, col_order]
  }
  
  if (!is.null(p_df) & write_labels) {
    write_labels <- p_df %>%
      rename(hpa_cluster = cluster, me_name = module) %>%
      filter(category == !!category) %>%
      # Only write FDR values < 0.05
      # mutate(p_adj = if_else(p_adj < .05, as.character(signif(p_adj, 1)), "")) %>%
      mutate(p_adj = if_else(p_adj < .05, "*", ""))
    
    # Filter out HPA clusters containing no FDR values < 0.05 if desired
    if (only_signif) {
      write_labels <- write_labels %>%
        filter(sum(p_adj == "*") > 0, .by = hpa_cluster)
      
      # Also make plotting data use the same clusters
      if (flip) {
        clust_include <- intersect(rownames(plt_dat), write_labels$hpa_cluster)
        plt_dat <- plt_dat[clust_include, ]
      } else {
        clust_include <- intersect(colnames(plt_dat), write_labels$hpa_cluster)
        plt_dat <- plt_dat[, clust_include]
      }
    }
    
    # Make wide for plotting
    write_labels <- write_labels %>%
      pivot_wider(id_cols = xy_name[2], names_from = !!xy_name[1], values_from = p_adj) %>%
      column_to_rownames(xy_name[2])
  }
  
  # Split rows or columns by sampletype (depending on flip)
  if (flip) {
    rowspl <- NULL
    colspl <- colnames(plt_dat) %>% str_replace("MD\\d+", "DBS") %>% str_replace("MP\\d+", "Plasma")
  } else {
    rowspl <- rownames(plt_dat) %>% str_replace("MD\\d+", "DBS") %>% str_replace("MP\\d+", "Plasma")
    colspl <- NULL
  }
  
  plt <- gghm(plt_dat, col_scale = col_scale,
              cell_labels = write_labels,
              cell_label_digits = label_digits,
              split_rows = rowspl, split_cols = colspl,
              ... = ...)
  
  # Option to have a second axis for HPA annotations
  if (sec_axis) {
    if (flip) {
      plt <- plt + scale_y_discrete(sec.axis = sec_axis(transform = "identity"))
    } else {
      plt <- plt + scale_x_discrete(sec.axis = sec_axis(transform = "identity")) +
        theme(axis.text.x.bottom = element_text(angle = 90, hjust = 1, vjust = .5))
    }
  }
  
  return(plt)
}

# HPA cluster heatmap with everything in the same plot so that cells are the same sizes, keeping only significant clusters
plot_wgcna_hpa_hm_all <- function(wgcna_in, metadata, p_df,
                                  col_scale = scale_fill_gradientn(colours = c("white", "#53C8E9", "#0080C7"),
                                                                   name = "Percent", limits = c(0, 100)),
                                  ...) {
  # p_df, long format data frame with unnested cluster p-values (containing module, (HPA) cluster, and adj_p)
  # from the test_wgcna_hpa function
  # ..., extra arguments to gghm()
  
  # Combine related HPA clusters for less clutter
  metadata$prot_info <- metadata$prot_info %>%
    mutate(across(contains("cluster"), function(x) {
      str_extract(x, "(?<=: ).+(?= - )")
    })) %>%
    # Further group blood cell categories
    mutate(blood_expression_cluster = case_when(
      str_detect(blood_expression_cluster, "^T-") ~ "T-cells",
      str_detect(blood_expression_cluster, "Dendritic|DCs") ~ "Dendritic cells",
      TRUE ~ blood_expression_cluster
    ))
  
  plt_dat <- wgcna_in %>%
    mutate(plt_dat = map(wgcna, function(x) {
      # Add HPA cluster assignments
      d_out <- x$colors %>%
        left_join(metadata$prot_info %>% select(protein, gene, contains(c("secretome", "cluster"))),
                  by = "protein") %>%
        # Unique proteins
        distinct(gene, me_name, .keep_all = TRUE) %>%
        # Long format to use all categories together
        pivot_longer(-c(protein, col, num, me_name, gene),
                     names_to = "category", values_to = "hpa_cluster") %>%
        # To get unique cluster names, paste on category name
        mutate(hpa_cluster = if_else(is.na(hpa_cluster),
                                     paste0("No cluster_._._", category),
                                     paste0(hpa_cluster, "_._._", category))) %>%
        count(me_name, category, hpa_cluster) %>%
        mutate(percent = n / sum(n) * 100, .by = c(me_name, category)) %>%
        # Get all combinations within each category
        group_by(category) %>%
        complete(me_name, hpa_cluster, fill = list(n = 0, percent = 0)) %>%
        ungroup()
      
    })) %>%
    pull(plt_dat) %>%
    bind_rows()
  
  # Order categories and put no cluster and put "No cluster", "No specific function", and "Non-specific" at the bottom
  plt_dat <- plt_dat %>%
    mutate(category = factor(category)) %>%
    arrange(category) %>%
    group_by(category) %>% nest() %>%
    mutate(new_data = map(data, function(x) {
      # "No cluster" last
      no_clust <- c(str_subset(x$hpa_cluster, "Non-specific|No annotated function"), str_subset(x$hpa_cluster, "No cluster")) %>% unique()
      clust_order <- unique(x$hpa_cluster)
      clust_order <- clust_order[-which(clust_order %in% no_clust)]
      clust_order <- append(clust_order, no_clust)
      
      x %>% mutate(hpa_cluster = factor(hpa_cluster, levels = clust_order)) %>%
        arrange(hpa_cluster) %>%
        mutate(hpa_cluster = as.character(hpa_cluster))
      
    })) %>% select(-data) %>%
    unnest(new_data)
  
  plt_dat <- plt_dat %>%
    pivot_wider(id_cols = hpa_cluster, names_from = me_name, values_from = percent) %>%
    column_to_rownames("hpa_cluster")
  
  # Get FDR values and the rows to keep
  p_df <- p_df %>%
    ungroup() %>%
    rename(hpa_cluster = cluster, me_name = module) %>%
    mutate(hpa_cluster = paste0(hpa_cluster, "_._._", category)) %>%
    # Only write FDR values < 0.05
    mutate(p_adj = if_else(p_adj < .05, "*", "")) %>%
    filter(sum(p_adj == "*") > 0, .by = hpa_cluster)
  
  # Keep the same rows in the plotting data
  clust_include <- intersect(rownames(plt_dat), p_df$hpa_cluster)
  plt_dat <- plt_dat[clust_include, ]
  
  # Make p data frame wide
  p_df <- p_df %>%
    pivot_wider(id_cols = hpa_cluster, names_from = me_name, values_from = p_adj) %>%
    column_to_rownames("hpa_cluster")
  
  # Split columns by sampletype and columns by expression category
  rowspl <- str_remove(rownames(plt_dat), ".*_\\._\\._") %>%
    str_remove_all("expression_cluster") %>%
    str_replace_all("_", " ") %>%
    str_to_sentence()
  colspl <- colnames(plt_dat) %>% str_replace("MD\\d+", "DBS") %>% str_replace("MP\\d+", "Plasma")
  
  plt <- gghm(plt_dat, col_scale = col_scale,
              cell_labels = p_df,
              split_rows = rowspl, split_cols = colspl,
              ... = ...)
  
  # Change HPA cluster labels on y axis to not include category name
  plt <- plt +
    scale_y_discrete(breaks = rownames(plt_dat),
                     labels = str_remove(rownames(plt_dat), "_\\._\\._.*"))
  
  return(plt)
}

test_wgcna_hpa <- function(wgcna_in, metadata, category = "secretome_location") {
  # Combine related HPA clusters for less clutter
  metadata$prot_info <- metadata$prot_info %>%
    mutate(across(contains("cluster"), function(x) {
      str_extract(x, "(?<=: ).+(?= - )")
    })) %>%
    # Further group blood cell categories
    mutate(blood_expression_cluster = case_when(
      str_detect(blood_expression_cluster, "^T-") ~ "T-cells",
      str_detect(blood_expression_cluster, "Dendritic|DCs") ~ "Dendritic cells",
      TRUE ~ blood_expression_cluster
    ))
  
  wgcna_in %>%
    # Add a column for test data for the output
    mutate(test_data = map(wgcna, function(x) {
      test_dat <- x$colors %>%
        left_join(metadata$prot_info %>% select(protein, hpa_cluster = !!category, gene),
                  by = "protein")
      
      n_per_module <- test_dat %>%
        # Unique proteins
        distinct(gene, me_name, .keep_all = TRUE) %>%
        count(me_name, hpa_cluster) %>%
        mutate(hpa_cluster = case_when(is.na(hpa_cluster) ~ "No cluster",
                                       TRUE ~ hpa_cluster)) %>%
        complete(me_name, hpa_cluster) %>%
        replace_na(list(n = 0, percent = 0))
      
      # Count clusters in the other modules combined
      # Not sum of test_dat since there could be duplicated proteins across modules
      n_other <- sapply(levels(x$colors$me_name)[-1], function(m) {
        n_other <- test_dat %>%
          filter(me_name != m) %>%
          distinct(gene, .keep_all = TRUE) %>%
          count(hpa_cluster, name = "n_other") %>%
          mutate(hpa_cluster = if_else(is.na(hpa_cluster),  "No cluster", hpa_cluster))
        
        n_per_module %>%
          filter(me_name == m) %>%
          left_join(n_other, by = "hpa_cluster") %>%
          # Fill in NAs that could result from zero counts in n_other 
          replace_na(list(n_other = 0)) %>%
          select(me_name, hpa_cluster, n_other, n)
        
      }, simplify = FALSE, USE.NAMES = TRUE)
      
    })) %>%
    # Do the tests
    # Per expression category
    mutate(p_cat = map(test_data, function(x) {
      pvalues <- lapply(x, function(y) {
        y %>% select(n_other, n) %>%
          fisher.test(alternative = "two.sided",
                      simulate.p.value = TRUE, B = 2000) %>%
          pluck("p.value")
      }) %>% unlist()
      
      data.frame(category = category,
                 module = names(pvalues),
                 p = pvalues,
                 # FDR adjustment
                 p_adj = p.adjust(pvalues, method = "fdr"))
      
    })) %>%
    # Per cluster within each category
    mutate(p_clust = map(test_data, function(x) {
      # Map over modules (imap to use module name at the end)
      imap(x, function(me, mod) {
        sapply(me$hpa_cluster, function(clust) {
          # Numbers in current cluster
          n_clust <- me %>% filter(hpa_cluster == clust)
          
          # Numbers in other clusters
          n_other <- me %>% filter(hpa_cluster != clust) %>%
            summarise(me_name = unique(me_name), n_other = sum(n_other), n = sum(n))
          
          d <- data.frame(n = c(n_clust$n, n_other$n),
                          n_other = c(n_clust$n_other, n_other$n_other))
          
          fp <- fisher.test(d)$p.value
          
          data.frame(category = category,
                     cluster = clust,
                     p = fp)
          
        }, simplify = FALSE, USE.NAMES = TRUE) %>%
          bind_rows() %>%
          mutate(module = mod)
        
      }) %>%
        bind_rows() %>%
        relocate(module, .before = cluster) %>%
        mutate(p_adj = p.adjust(p, method = "fdr"))
      
    })) %>%
    select(sampletype, test_data, p_cat, p_clust)
}

# Make a module summary table
make_wgcna_module_table <- function(wgcna_in, metadata,
                                    module_pres, qc_raw, qc_pqn) {
  # module_pres, results from module preservation analyses
  
  tbl_out <- wgcna_in %>% mutate(module_size = map(wgcna, function(x) {
    # Count numbers of assays and unique proteins in each module
    counts <- x$colors %>%
      left_join(metadata$prot_info %>% select(protein, gene), by = "protein") %>%
      summarise(n_assays = length(unique(protein)),
                n_proteins = length(unique(gene)),
                .by = me_name) %>%
      mutate(percent_proteome = n_assays / sum(n_assays) * 100, .after = n_assays) %>%
      arrange(me_name)
    
    # Add some QC things
    sampletype_corr <- qc_pqn$corr %>%
      left_join(x$colors %>% select(protein, me_name), by = "protein") %>%
      summarise(sampletype_cor_median = median(corr, na.rm = TRUE), .by = me_name)
    cvs <- x$colors %>%
      select(protein, me_name) %>%
      # CVs for both sampletypes for PQN and raw data
      left_join(get_median_cv(qc_pqn$cv), by = "protein") %>%
      rename(plasma_pqn = Plasma, dbs_pqn = DBS) %>%
      left_join(get_median_cv(qc_raw$cv), by = "protein") %>%
      rename(plasma_raw = Plasma, dbs_raw = DBS) %>%
      summarise(cv_plasma_pqn_median = median(plasma_pqn, na.rm = TRUE),
                cv_dbs_pqn_median = median(dbs_pqn, na.rm = TRUE),
                delta_cv_pqn_plasma_minus_dbs = cv_plasma_pqn_median - cv_dbs_pqn_median,
                percent_lower_cv_in_dbs = mean(plasma_pqn > dbs_pqn, na.rm = TRUE) * 100,
                cv_plasma_raw_median = median(plasma_raw, na.rm = TRUE),
                cv_dbs_raw_median = median(dbs_raw, na.rm = TRUE),
                .by = me_name)
    iqrs <- x$colors %>%
      select(protein, me_name) %>%
      left_join(qc_pqn$iqr, by = "protein") %>%
      summarise(iqr_plasma_pqn_median = median(Plasma, na.rm = TRUE),
                iqr_dbs_pqn_median = median(DBS, na.rm = TRUE),
                .by = me_name)
    
    # Some metadata annotations
    mt <- x$colors %>%
      select(protein, me_name) %>%
      left_join(metadata$prot_info %>%
                  select(protein, blood_conc_ms, method, secretome_function),
                by = "protein") %>%
      summarise(blood_conc_ms_median = median(blood_conc_ms, na.rm = TRUE),
                percent_blood_conc_known = mean(!is.na(blood_conc_ms)) * 100,
                percent_secretome_annot = mean(!is.na(secretome_function)) * 100,
                percent_pea = mean(method == "PEA") * 100,
                percent_dia = mean(method == "DIA") * 100,
                percent_nulisa = mean(method == "NULISA") * 100,
                percent_prm = mean(method == "PRM") * 100,
                .by = me_name)
    
    left_join(counts, sampletype_corr, by = "me_name") %>%
      left_join(cvs, by = "me_name") %>%
      left_join(iqrs, by = "me_name") %>%
      left_join(mt, by = "me_name")
  })) %>%
    select(sampletype, module_size) %>%
    unnest(module_size)
  
  # Add module preservation
  mod_pres <- module_pres %>%
    select(sampletype, z) %>%
    unnest(z) %>%
    select(sampletype, me_name,
           z_quality = z_qual, median_rank_quality = median_rank_qual,
           z_preservation = z_pres, median_rank_preservation = median_rank_pres)
  
  tbl_out <- tbl_out %>%
    left_join(mod_pres, by = c("sampletype", "me_name")) %>%
    rename(module = me_name)
  
  return(tbl_out)
}

plot_wgcna_sizes <- function(wgcna) {
  wgcna %>% mutate(size_tbl = map(wgcna, function(x) {
    x$colors %>% count(me_name) %>% mutate(sampletype = sampletype)
  })) %>% pull(size_tbl) %>%
    bind_rows() %>%
    mutate(col = case_when(str_detect(me_name, "MP0|MD0") ~ "grey",
                           TRUE ~ sampletype)) %>%
    ggplot(aes(x = me_name, y = n, fill = col)) +
    geom_col(show.legend = FALSE) +
    labs(x = "Module", y = "Number of assays") +
    scale_fill_manual(values = c("grey" = "grey85", "DBS" = "#FB9A99", "Plasma" = "#a6cee3")) +
    theme_classic() +
    theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = .5))
}

plot_wgcna_blood_conc <- function(wgcna, metadata) {
  wgcna %>% mutate(prots = map(wgcna, function(x) {
    x$colors %>% select(protein, me_name) %>% mutate(sampletype = sampletype)
  })) %>% pull(prots) %>%
    bind_rows() %>%
    mutate(col = case_when(str_detect(me_name, "MP0|MD0") ~ "grey", TRUE ~ sampletype)) %>%
    left_join(metadata$prot_info %>% select(protein, blood_conc_ms), by = "protein") %>%
    filter(!is.na(blood_conc_ms)) %>%
    ggplot(aes(x = me_name, y = blood_conc_ms)) +
    geom_beeswarm(aes(colour = col), cex = .35, size = 1, show.legend = FALSE) +
    geom_boxplot(width = .15, outliers = FALSE, alpha = 0) +
    scale_y_log10(breaks = 10**(4:12), labels = parse(text = paste0("10^", 4:12))) +
    scale_colour_manual(values = c("grey" = "grey85", "DBS" = "#FB9A99", "Plasma" = "#a6cee3")) +
    labs(x = "Module", y = "Blood concentration [pg/L]") +
    theme_classic() +
    theme(panel.grid.major.y = element_line(colour = "grey90", linetype = 3),
          axis.text.x = element_text(angle = 90, hjust = 1, vjust = .5))
}

plot_wgcna_sampletype_cor <- function(wgcna, qc_pqn) {
  wgcna %>% mutate(prots = map(wgcna, function(x) {
    x$colors %>% select(protein, me_name) %>% mutate(sampletype = sampletype)
  })) %>% pull(prots) %>%
    bind_rows() %>%
    mutate(col = case_when(str_detect(me_name, "MP0|MD0") ~ "grey", TRUE ~ sampletype)) %>%
    left_join(qc_pqn$corr %>% mutate(corr = corr[, 1]) %>% select(protein, corr), by = "protein") %>%
    filter(!is.na(corr)) %>%
    ggplot(aes(x = me_name, y = corr)) +
    geom_hline(yintercept = 0, linetype = 2, colour = "grey90") +
    geom_beeswarm(aes(colour = col), cex = .35, size = 1, show.legend = FALSE) +
    geom_boxplot(width = .15, outliers = FALSE, alpha = 0) +
    scale_colour_manual(values = c("grey" = "grey85", "DBS" = "#FB9A99", "Plasma" = "#a6cee3")) +
    labs(x = "Module", y = "Plasma-DBS rho") +
    theme_classic() +
    theme(panel.grid.major.y = element_line(colour = "grey90", linetype = 3),
          axis.text.x = element_text(angle = 90, hjust = 1, vjust = .5))
}

plot_wgcna_hba1_cor <- function(wgcna, hba_cor) {
  wgcna %>% mutate(plt_dat = map(wgcna, function(x) {
    # Get HBA1 correlation per sampletype
    st <- sampletype
    x$colors %>% select(protein, me_name) %>%
      left_join(hba_cor %>% filter(sampletype == st) %>%
                  select(protein, sampletype, cor), by = "protein")
  })) %>%
    ungroup() %>%
    pull(plt_dat) %>%
    bind_rows() %>%
    mutate(col = case_when(str_detect(me_name, "MP0|MD0") ~ "grey", TRUE ~ sampletype)) %>%
    ggplot(aes(x = me_name, y = cor)) +
    geom_hline(yintercept = 0, linetype = 2, colour = "grey90") +
    geom_beeswarm(aes(colour = col), cex = .35, size = 1, show.legend = FALSE) +
    geom_boxplot(width = .15, outliers = FALSE, alpha = 0) +
    scale_colour_manual(values = c("grey" = "grey85", "DBS" = "#FB9A99", "Plasma" = "#a6cee3")) +
    labs(x = "Module", y = "Correlation with HBA1") +
    theme_classic() +
    theme(panel.grid.major.y = element_line(colour = "grey90", linetype = 3),
          axis.text.x = element_text(angle = 90, hjust = 1, vjust = .5))
}

# Trait-ME correlation
correlate_wgcna_traits <- function(wgcna, metadata) {
  cor_out <- wgcna %>%
    mutate(trait_cor = map(wgcna, function(x) {
      tr <- metadata$samp_info %>%
        select(samples, age_num, sex, medicine, herbal,
               nicotine, sample2freezer, time_centrifugation) %>%
        filter(samples %in% rownames(x$MEs)) %>%
        mutate(samples = factor(samples, levels = rownames(x$MEs))) %>%
        arrange(samples) %>%
        column_to_rownames("samples") %>%
        model.matrix(~ ., .) %>% as.data.frame() %>%
        select(-`(Intercept)`) %>%
        rename("Sex (M)" = sexM, "Age" = age_num, "Medicine (Yes)" = medicineYES,
               "Herbal (Yes)" = herbalYES, "Nicotine (Yes)" = nicotineYES,
               "Centrifugation time" = time_centrifugation, "Sampling to freezer time" = sample2freezer)
      
      ggcorrhm(tr, x$MEs, p_values = TRUE, p_adjust = "fdr",
               cor_method = "spearman", cell_labels = TRUE,
               return_data = TRUE, cluster_rows = FALSE,
               col_name = "Spearman Rho")$plot_data
    })) %>%
    ungroup() %>%
    select(sampletype, trait_cor) %>%
    unnest(trait_cor) %>%
    rename(rho = value)
  
  return(cor_out)
}

plot_wgcna_trait_cor <- function(wgcna_trait_cor) {
  # mark_p_adj, logical, if TRUE mark based on adjusted p-values, otherwise use nominal p
  dat_long <- wgcna_trait_cor %>%
    rename(.col_facets = sampletype)
  
  max_cor <- max(abs(dat_long$rho))
  
  dat_wide <- dat_long %>%
    pivot_wider(id_cols = row, names_from = col, values_from = rho) %>%
    column_to_rownames("row")
  
  col_facets <- distinct(dat_long, .col_facets, col)
  col_facets <- col_facets[match(colnames(dat_wide), col_facets$col), ".col_facets", drop = TRUE]
  
  ggcorrhm(dat_wide, cor_in = TRUE, col_scale = "RdBu_rev",
           mode = 19, split_cols = col_facets, col_name = "Spearman\nRho",
           names_cols_side = "bottom", split_cols_side = "top",
           limits = c(-max_cor, max_cor),
           size_scale = scale_size_continuous(transform = scales::trans_new("abs", abs, abs),
                                              range = c(3, 8),
                                              guide = "none")) +
    ggnewscale::new_scale_colour() +
    geom_point(aes(x = col, y = row, size = rho, colour = dummy),
               shape = 21, stroke = 1,
               data = dat_long %>%
                 filter(p_val < .05) %>%
                 mutate(dummy = "p < 0.05")) +
    scale_colour_manual(values = 1, name = NULL,
                        guide = guide_legend(order = 2, override.aes = list(size = 3))) +
    ggnewscale::new_scale_colour() +
    geom_point(aes(x = col, y = row, colour = dummy),
               shape = "*", size = 4,
               data = dat_long %>%
                 filter(p_adj < 0.05) %>%
                 mutate(dummy = "FDR < 0.05")) +
    scale_colour_manual(values = 1, name = NULL,
                        guide = guide_legend(order = 3, override.aes = list(size = 5))) +
    theme(strip.text = element_text(size = 14),
          axis.text = element_text(size = 11),
          axis.text.x.bottom = element_text(size = 11, vjust = .5),
          panel.spacing = unit(.5, "lines"),
          legend.text = element_text(size = 10),
          legend.spacing.y = unit(.05, "lines"))
}

make_wgcna_paired_prot_table <- function(wgcna, dupl_corr) {
  # Get assay module memberships
  module_mem <- mutate(wgcna, md = map(wgcna, function(x) x$colors %>%
                                         select(protein, module = me_name))) %>%
    select(sampletype, md) %>% unnest(md)
  # Check if assay pairs are in the same module
  dupl_corr_mod <- dupl_corr %>%
    select(sampletype, gene, prot1, prot2, corr, methods) %>%
    left_join(module_mem %>% rename(module1 = module),
              by = c("sampletype" = "sampletype", "prot1" = "protein")) %>%
    left_join(module_mem %>% rename(module2 = module),
              by = c("sampletype" = "sampletype", "prot2" = "protein")) %>%
    mutate(module_same = module1 == module2)
  
  # Counts, percents, and median correlation where not both are in module 0
  tbl_out <- dupl_corr_mod %>%
    filter(!(str_detect(module1, "M.0") & str_detect(module2, "M.0"))) %>%
    summarise(n_same = sum(module_same),
              n_different = n() - n_same,
              percent_same = n_same / n() * 100,
              percent_different = n_different / n() * 100,
              median_corr_same = median(corr[module_same == TRUE], na.rm = TRUE),
              median_corr_different = median(corr[module_same == FALSE], na.rm = TRUE),
              .by = c(methods, sampletype)) %>%
    arrange(methods) %>%
    # Put DIA;DIA at the end since it only has DBS
    slice(c(2:nrow(.), 1))
  
  return(tbl_out)
}