# Make a big table file for large supplementary tables
write_big_table <- function(metadata, median_values,
                            qc_raw, qc_pqn,
                            hba_cor,
                            inter_cv,
                            da_results,
                            corr_results,
                            conc_table,
                            colnames_abd, prot_plasma, prot_dbs,
                            assoc_results, #assoc_interactions,
                            dupl_corr,
                            wgcna_results,
                            wgcna_fisher,
                            wgcna_module_tbl,
                            wgcna_trait_cor) {
  # median_values, data frame of median values for each assay and data version
  # qc_raw,qc_pqn, QC results for raw and PQN data for CV and IQR columns
  # hba_cor, correlations with HBA1 from raw data
  # inter_cv, inter-day CVs from DIA and NULISA
  # da_results, differential abundance results
  # corr_results, paired correlations (raw data)
  # conc_table, concentration table from absquant assays
  # colnames_abd, prot_plasma, prot_dbs, character vectors of colnames of data_abd (for shared proteome),
  # plasma-specific assays and DBS-specific assays
  # assoc_results, metadata linear associations
  # assoc_interactions, age:sex interaction association results
  # dupl_corr, correlations between assays targeting the same protein
  # wgcna_results, results from run_wgcna
  # wgcna_fisher_clust, results from fisher tests on wgcna modules
  # wgcna_module_tbl, summary table of module sizes, QC things, and preservation
  # wgcna_trait_cor, wgcna ME correlation with traits
  
  # Calculate median CVs of the individuals for each assay
  cv_tbl_raw <- qc_raw$cv %>%
    summarise(CV_plasma_raw = median(c(Plasma_1, Plasma_2), na.rm = TRUE),
              CV_DBS_raw = median(c(DBS_1, DBS_2), na.rm = TRUE),
              .by = protein)
  cv_tbl_pqn <- qc_pqn$cv %>%
    summarise(CV_plasma_pqn = median(c(Plasma_1, Plasma_2), na.rm = TRUE),
              CV_DBS_pqn = median(c(DBS_1, DBS_2), na.rm = TRUE),
              .by = protein)
  # Get IQRs too
  iqr_tbl_raw <- rename(qc_raw$iqr, IQR_plasma_raw = Plasma, IQR_DBS_raw = DBS)
  iqr_tbl_pqn <- rename(qc_pqn$iqr, IQR_plasma_pqn = Plasma, IQR_DBS_pqn = DBS)
  
  hba_cor_wide <- hba_cor %>%
    pivot_wider(id_cols = protein, names_from = sampletype, values_from = cor) %>%
    rename(HBA1_corr_plasma = Plasma, HBA1_corr_dbs = DBS)
  
  # Make one df from wgcna module membership dfs
  wgcna_modules <- wgcna_results %>%
    mutate(col = map(wgcna, function(x) {
      me_col_name <- paste0("wgcna_module_", tolower(sampletype))
      x$colors %>% select(protein, me_name) %>%
        `colnames<-`(c("protein", me_col_name))
    })) %>% pull(col) %>% reduce(left_join, by = "protein")
  
  wgcna_fisher_clust <- lapply(wgcna_fisher, function(x) {
    x %>% select(sampletype, p_clust) %>% unnest(p_clust)
  }) %>% bind_rows()
  
  table_out <- list(
    "S1, protein list" = metadata$prot_info %>%
      left_join(median_values, by = "protein") %>%
      left_join(corr_results, by = "protein") %>%
      left_join(hba_cor_wide, by = "protein") %>%
      left_join(cv_tbl_raw, by = "protein") %>%
      left_join(cv_tbl_pqn, by = "protein") %>%
      left_join(iqr_tbl_raw, by = "protein") %>%
      left_join(iqr_tbl_pqn, by = "protein") %>%
      rename(sampletype_correlation = corr, platform = method) %>%
      # Add which proteome they belong to
      mutate(proteome = case_when(protein %in% colnames_abd ~ "Shared",
                                  protein %in% prot_plasma ~ "Plasma",
                                  protein %in% prot_dbs ~ "DBS",
                                  TRUE ~ NA)) %>%
      # Add WGCNA module memberships
      left_join(wgcna_modules, by = "protein") %>%
      relocate(protein, gene, uniprot, gene_description,
               contains("detectability"),
               platform, unit, sampletype_correlation,
               contains("HBA1_corr"),
               starts_with("median_"), starts_with("CV_"), starts_with("IQR"),
               proteome, contains("wgcna")) %>%
      rename(assay = protein) %>%
      select(-panel),
    "S2, concentrations" = conc_table %>%
      rename_with(tolower) %>%
      rename(platform = method),
    "S3, inter-day CV" = inter_cv,
    "S4, associations" = assoc_results %>%
      rename(estimate = est, variable = response) %>%
      pivot_wider(id_cols = c(name, sampletype),
                  names_from = variable,
                  values_from = c(estimate, p, adj_p)) %>%
      arrange(name) %>% rename(assay = name) %>%
      left_join(metadata$prot_info %>%
                  select(protein, gene, uniprot),
                by = c("assay" = "protein")) %>%
      relocate(assay, gene, uniprot),
    "S5, DA results" = da_results$results %>%
      rename(assay = name) %>%
      select(-method),
    "S6, Paired assay correlation" = dupl_corr %>%
      rename(assay1 = prot1, assay2 = prot2, rho = corr, platforms = methods) %>%
      pivot_wider(id_cols = c(gene, assay1, assay2, platforms),
                  names_from = sampletype, values_from = rho) %>%
      rename(rho_DBS = DBS, rho_Plasma = Plasma) %>%
      mutate(rho_delta = rho_DBS - rho_Plasma),
    "S7, WGCNA module summary" = wgcna_module_tbl,
    "S8, WGCNA trait correlation" = wgcna_trait_cor %>%
      select(trait = row, module = col, rho, p = p_val, adj_p = p_adj) %>%
      mutate(sampletype = case_when(str_detect(module, "^MP") ~ "Plasma",
                                    str_detect(module, "^MD") ~ "DBS"),
             .before = trait),
    "S9, WGCNA Fisher test results" = wgcna_fisher_clust %>%
      rename(hpa_category = category, hpa_cluster = cluster, adj_p = p_adj) %>%
      ungroup() %>%
      select(-sampletype)
  )
  
  col_descr <- lapply(table_out, function(x) {
    # Include an NA value for the sheet description
    c(NA, colnames(x) %>%
        # Bunch together some columns as they follow the same pattern
        str_replace_all("^CV_.*", "CV_X") %>%
        str_replace_all("^IQR_.*", "IQR_X") %>%
        str_replace_all("^detectability_.*", "detectability_X") %>%
        str_replace_all("HBA1_corr_.*", "HBA1_corr_X") %>%
        str_replace_all("median_(raw|pqn|abd)_(plasma|DBS)", "median_X_Y") %>%
        str_replace_all(".*_cluster$", "X_cluster") %>%
        str_replace_all("^estimate_.*", "estimate_X") %>%
        str_replace_all("^p_.*", "p_X") %>%
        str_replace_all("^adj_p_.*", "adj_p_X") %>%
        # str_replace_all("^n_.*", "n_X") %>%
        str_replace_all("assay\\d", "assayN") %>%
        str_replace_all("rho_.*", "rho_X") %>%
        str_replace_all("percent_DBS|percent_Plasma", "percent_X") %>%
        str_replace_all("wgcna_module_.*", "wgcna_module_X") %>%
        str_replace_all("^.+_conc$", "X_conc") %>%
        str_replace_all("cv_.*_.*_median", "cv_X_Y_median") %>%
        str_replace_all("iqr_.*_.*_median", "iqr_X_Y_median") %>%
        str_replace_all("percent_(pea|dia|nulisa|prm)", "percent_X") %>%
        str_replace_all("z_(quality|preservation)", "z_X") %>%
        str_replace_all("median_rank_(quality|preservation)", "median_rank_X") %>%
        unique())
  }) %>%
    # Turn into data frame
    enframe() %>% unnest(value) %>%
    rename(Sheet = name, Column = value) %>%
    mutate(Description = case_when(
      Sheet == "S1, protein list" & is.na(Column) ~ "List of assays included in the study",
      Column == "assay" ~ "Unique assay identifier",
      Column == "gene" ~ "Gene of targeted protein",
      Column == "uniprot" ~ "UniProt ID of targeted protein",
      Column == "gene_description" ~ "Details of gene",
      Column == "platform" ~ "Assay platform",
      Column == "detectability_X" ~ "Percentage of samples where the assay was detected (above LOD or not NA), by sample type",
      Column == "unit" ~ "Measurement unit",
      Column == "sampletype_correlation" ~ "Spearman correlation between the measurements of the same assay in plasma and DBS.",
      Column == "HBA1_corr_X" ~ "Correlation between the assay and HBA1 measured in DIA (HBA1_DIA) in the corresponding sample type.",
      Column == "median_X_Y" ~ "Median value of assay, measured in data version X (raw, PQN, or abundance shifted) in sample type Y.",
      Column == "CV_X" ~ "Coefficient of variation [%] in plasma and DBS. The medians of the CV% from two individuals with three replicates each. Either from raw or ProtPQN-normalised (only high-confidence assays) data",
      Column == "IQR_X" ~ "Interquartile range (IQR) in plasma and DBS from raw and ProtPQN-normalised data.",
      Column == "proteome" ~ "Which 'proteome' the assay belongs to, based on detectability thresholds described in the text.",
      Column == "wgcna_module_X" ~ "WGCNA module assignments for the shared proteome, where X is the sample type",
      Column == "secretome_location" ~ "HPA secretome location annotation",
      Column == "secretome_function" ~ "HPA secretome function annotation",
      Column == "X_cluster" ~ "HPA UMAP cluster of given category",
      Column == "blood_conc_ms" ~ "Concentration in blood [pg/L] as measured by MS, from the HPA portal.",
      Sheet == "S2, concentrations" & is.na(Column) ~ "Concentration ranges of assays with absolute quantification",
      Column == "gene_extended" ~ "Assay identifier consisting of the gene name with the detected peptide (if applicable)",
      Column == "gene_extended_short" ~ "Assay identifier where the peptide has been given a number instead",
      Column == "X_conc" ~ "Mean, median, minimum, maximum, and standard deviation of the concentration",
      Column == "detectability" ~ "Percentage of sample where the assay was detected (for that sample type).",
      Sheet == "S3, inter-day CV" & is.na(Column) ~ "Inter-day coefficient of variation for protein targets by DIA-MS and NULISA",
      Column == "mean_inter_CV_percent" ~ "Inter-day coefficient of variation [%] in plasma and DBS. The mean of the CV% from two individuals with three replicates each. From ProtPQN-normalised data",
      Sheet == "S4, associations" & is.na(Column) ~ "Linear associations between pre-analytical/analytical variables and protein levels",
      Column == "sampletype" ~ "Sample type included in analysis",
      Column == "estimate_X" ~ "Estimate from linear model for variable X",
      Column == "p_X" ~ "P-value from linear model for variable X",
      Column == "adj_p_X" ~ "Adjusted p-value (FDR) from variable X",
      Sheet == "S5, DA results" & is.na(Column) ~ "Differential abundance analysis results from limma",
      Column == "logFC" ~ "log2(fold change) (DBS / plasma) of assay",
      Column == "anchor" ~ "Anchor used to shift logFC distribution",
      Column == "average_value" ~ "Average value across all samples",
      Column == "t" ~ "Test statistic",
      Column == "p" ~ "Nominal p-value",
      Column == "adj_p" ~ "Adjusted p-value (Benjamini-Hochberg, FDR)",
      Column == "B" ~ "Log-odds that a protein is differentially abundant",
      Column == "category" ~ "Abundance category based on fold change",
      Sheet == "S6, Paired assay correlation" & is.na(Column) ~ "Correlations between assays targeting the same protein.",
      Column == "assayN" ~ "The two assays being compared",
      Column == "platforms" ~ "The platforms that the assays belong to",
      Column == "rho_X" ~ "Spearman correlation in plasma, DBS samples, and the difference (DBS - plasma)",
      Sheet == "S7, WGCNA module summary" & is.na(Column) ~ "Summary statistics for WGCNA modules",
      Column == "n_assays" ~ "Number of assays in the module",
      Column == "percent_proteome" ~ "The percent of the shared proteome made up the the assays in the module",
      Column == "n_proteins" ~ "Number of proteins targeted by the assays in the module",
      Column == "sampletype_cor_median" ~ "Median Spearman correlation between measurements of the same assay in plasma and DBS",
      Column == "cv_X_Y_median" ~ "Median CV% per sample matrix (X) and data (Y, pqn or raw) in each module",
      Column == "delta_cv_pqn_plasma_minus_dbs" ~ "Difference (plasma - DBS) in median CV for the module for PQN data",
      Column == "percent_lower_cv_in_dbs" ~ "Percent of assays in module with where CV was lower for DBS and plasma",
      Column == "iqr_X_Y_median" ~ "Median IQR per sample matrix (X) and data (Y, pqn or raw) in each module",
      Column == "blood_conc_ms_median" ~ "Median concentration in blood [pg/L] per module as measured by MS, from the HPA portal",
      Column == "percent_blood_conc_known" ~ "Percent of assays where the blood concentration is known (blood_conc_ms in Data S1)",
      Column == "percent_secretome_annot" ~ "Percent of assays with secretome annotation, from the HPA portal",
      Column == "percent_X" ~ "Percent of assays measured by the different platforms (X: dia, pea, nulisa, prm)",
      Column == "z_X" ~ "Z summary statistic for the module, where X is either the quality or preservation metric",
      Column == "median_rank_X" ~ "Median rank statistic for the module, where X is either the quality or the preservation metric",
      Sheet == "S8, WGCNA trait correlation" & is.na(Column) ~ "Results from correlation analysis of WGCNA module with trait information",
      Column == "trait" ~ "Tested variable",
      Column == "rho" ~ "Spearman correlation",
      Sheet == "S9, WGCNA Fisher test results" & is.na(Column) ~ "Results from Fisher's exact test on WGCNA module HPA cluster annotations",
      Column == "hpa_category" ~ "HPA expression category",
      Column == "module" ~ "WGCNA module. Those with P are made from plasma samples and those with D are made from DBS samples",
      Column == "hpa_cluster" ~ "Cluster within the HPA expression category. Clusters of the same cell type or tissue have been merged"
    )) %>%
    mutate(Sheet = case_when(is.na(Column) ~ Sheet, TRUE ~ NA))
  
  table_out <- append(list("Descriptions" = col_descr), table_out)
  
  fn <- make_filename("big_table", "supplementary_data.xlsx")
  write.xlsx(table_out, fn, asTable = TRUE)
  fn
}
