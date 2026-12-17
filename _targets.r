# Normalisation and analysis pipeline
library(targets)
library(tarchetypes)
library(here)
library(arrow)              # Read parquet file
library(readxl)
library(dplyr)
library(ggplot2)
library(ggrepel)
library(ggridges)
library(GGally)             # Pairs plots of correlations
library(ggh4x)              # More flexible facet handling
library(ggbeeswarm)         # Beeswarm plots
library(ComplexUpset)
library(ggpubr)             # p-values in a plot
library(tibble)
library(tidyr)
library(purrr)
library(stringr)
library(readr)
library(ProtPQN)            # Normalisation
library(table1)             # Sample demographics table
library(pdftools)           # Embedding PDF figures in reports
library(patchwork)
library(openxlsx)           # Save output to excel tables
library(rlang)              # Handling tidy input
library(limma)
library(qpdf)               # Combine pdfs into one
library(multimode)
library(tidymodels)         # Machine learning libraries
library(probably)           # Prediction and probabilities for ML
library(WGCNA)
library(ggalluvial)
library(circlize)
library(ggcorrheatmap)
library(ggplotify)
library(cowplot)
library(progress)
library(future)             # Parallelisation
library(future.apply)       # Parallelisation (used in ML part, but not really since it's disabled by the package in favour of target parallelisation)

# !!Set working directory for running pipeline to the same as where this script is located!!
# (if in RStudio, right click on the tab and 'Set Working Directory')

source("functions_helpers.R")
source("functions_data_prep.R")
source("functions_qc.R")
source("functions_da.R")
source("functions_wgcna.R")
source("functions_ml.R")
source("functions_misc.R")

source("load_data.r")
source("ggsave_multi.r")
source("tidy_ml.r")
source("tidy_ml_nested.r")
source("write_big_table.r")

### Pipeline ###
list(
  ### Data loading and processing ###
  
  # Get data from different methods and combine into one list with wide format data and metadata
  tar_target(
    data_list,
    load_data()
  ),
  tar_target(
    data_raw,
    get_values(data_list)
  ),
  tar_target(
    metadata,
    get_metadata(data_list)
  ),
  
  # Normalise (ProtPQN) per sample type and method
  tar_target(
    data_pqn,
    run_pqn(data_raw, metadata) %>%
      # Filter for proteins detected >75% in both sample types
      filter_det(metadata, 75, 75)
  ),
  
  # Shift using median of abundant secreted proteins (based on DIA)
  tar_target(
    data_abd,
    abund_shift_norm(data_pqn, metadata)
  ),
  # Plot the differences
  tar_target(
    abund_med_plot,
    ggsave(filename = make_filename("analysis", "abund_shift_plot.pdf"),
           plot_abund_medians(data_pqn, metadata),
           height = 4, width = 4),
    format = "file"
  ),
  
  ### Data descriptions ###
  
  # table1
  tar_target(
    sample_demographics,
    make_table1(metadata)
  ),
  
  ### Data comparisons ###
  
  # Sample boxplots for PQN data
  tar_target(
    sample_boxplots,
    ggsave(make_filename("qc", "sample_boxplots_pqn.pdf"),
           plot = make_sample_boxplots(data_pqn, metadata),
           height = 5, width = 16),
    format = "file"
  ),
  # Protein medians plotted for different data
  tar_target(
    prot_median_plot,
    ggsave(make_filename("qc", "protein_medians.pdf"),
           plot = make_prot_median_plot(data_raw, metadata) +
             make_prot_median_plot(data_pqn, metadata) +
             make_prot_median_plot(data_abd, metadata) +
             plot_layout(axis_titles = "collect") & coord_fixed(),
           height = 4, width = 12),
    format = "file"
  ),
  
  # Plot detectability histograms
  tar_target(
    det_hist_plot,
    ggsave(make_filename("qc", "detectability_histogram.pdf"),
           make_det_histogram(metadata),
           height = 5, width = 5),
    format = "file"
  ),
  # and an upset plot
  tar_target(
    det_upset_plot,
    ggsave(make_filename("qc", "detectability_upset.pdf"),
           make_det_upset_plot(metadata, FALSE),
           height = 6, width = 6),
    format = "file"
  ),
  # one by method
  tar_target(
    det_upset_plot_method,
    ggsave(make_filename("qc", "detectability_upset_method.pdf"),
           wrap_plots(make_det_upset_plot(metadata, TRUE)),
           height = 10, width = 10),
    format = "file"
  ),
  
  # Detectability in samples
  tar_target(
    sample_det,
    calc_samp_det(data_list)
  ),
  
  # Make PCA plots
  tar_target(
    pca_raw,
    run_pca(data_raw, metadata)
  ),
  tar_target(
    pca_pqn,
    run_pca(data_pqn, metadata)
  ),
  tar_target(
    pca_abd,
    run_pca(data_abd, metadata)
  ),
  
  
  tar_target(
    pca_plot_raw,
    ggsave(filename = make_filename("qc", "pca_raw.pdf"),
           plot = plot_pca(pca_raw, col_vec = metadata$samp_info[match(rownames(pca_raw$x),
                                                                       metadata$samp_info$samples),
                                                                 "sampletype", drop = TRUE]),
           height = 6, width = 7),
    format = "file"
  ),
  tar_target(
    pca_plot_pqn,
    ggsave(filename = make_filename("qc", "pca_pqn.pdf"),
           plot = plot_pca(pca_pqn, col_vec = metadata$samp_info[match(rownames(pca_pqn$x),
                                                                       metadata$samp_info$samples),
                                                                 "sampletype", drop = TRUE]),
           height = 6, width = 7),
    format = "file"
  ),
  tar_target(
    pca_plot_abd,
    ggsave(filename = make_filename("qc", "pca_abd.pdf"),
           plot = plot_pca(pca_abd, col_vec = metadata$samp_info[match(rownames(pca_abd$x),
                                                                       metadata$samp_info$samples),
                                                                 "sampletype", drop = TRUE]),
           height = 6, width = 7),
    format = "file"
  ),
  
  # Combined PCA plots of all samples PCA + per sample type PCA
  tar_target(
    pca_plot_combined_raw,
    {
      comb_pca <- plot_pca_combined(data_raw, metadata)
      plt <- wrap_plots(append(list(comb_pca$pca_all), comb_pca$pca_sampletype),
                        design = "AAAB\nAAAC")
      ggsave(filename = make_filename("qc", "pca_combined_raw.pdf"),
             plot = plt, height = 5, width = 8)
    },
    format = "file"
  ),
  tar_target(
    pca_plot_combined_pqn,
    {
      comb_pca <- plot_pca_combined(data_pqn, metadata)
      plt <- wrap_plots(append(list(comb_pca$pca_all), comb_pca$pca_sampletype),
                        design = "AAAB\nAAAC")
      ggsave(filename = make_filename("qc", "pca_combined_pqn.pdf"),
             plot = plt, height = 5, width = 8)
    },
    format = "file"
  ),
  tar_target(
    pca_plot_combined_abd,
    {
      comb_pca <- plot_pca_combined(data_abd, metadata)
      plt <- wrap_plots(append(list(comb_pca$pca_all), comb_pca$pca_sampletype),
                        design = "AAAB\nAAAC")
      ggsave(filename = make_filename("qc", "pca_combined_abd.pdf"),
             plot = plt, height = 5, width = 8)
    },
    format = "file"
  ),
  
  # Detectability comparison
  tar_target(
    detectability_table,
    make_det_table(metadata)
  ),
  tar_target(
    detectability_plot,
    ggsave(make_filename("qc", "detectability_comp.pdf"),
           make_det_plot(detectability_table), height = 6, width = 7),
    format = "file"
  ),
  
  # Compute CVs, sample type correlations, and IQRs
  tar_target(
    qc_raw,
    compute_qc(data_raw, metadata)
  ),
  # Check raw data filtered for high-detectability proteins for a more intuitive comparison
  tar_target(
    qc_raw_filtered,
    compute_qc(filter_det(data_raw, metadata, 75, 75), metadata)
  ),
  tar_target(
    qc_pqn,
    compute_qc(data_pqn, metadata)
  ),
  tar_target(
    qc_abd,
    compute_qc(data_abd, metadata)
  ),
  
  # Save a platform comparison table
  tar_target(
    method_table,
    make_method_table(qc_pqn, metadata)
  ),
  tar_target(
    method_table_file,
    save_method_table(method_table, make_filename("qc", "method_comparison_pqn.xlsx")),
    format = "file"
  ),
  # Upset of protein overlap
  tar_target(
    method_upset_all,
    ggsave(make_filename("qc", "method_upset.pdf"),
           make_method_upset(metadata),
           height = 4, width = 5),
    format = "file"
  ),
  tar_target(
    method_upset_highconf,
    ggsave(make_filename("qc", "method_upset_highconf.pdf"),
           list(prot_info = metadata$prot_info %>%
                  filter(protein %in% colnames(data_pqn))) %>%
             make_method_upset(),
           height = 4, width = 5),
    format = "file"
  ),
  # Table of concentrations from absolute quantification assays
  tar_target(
    conc_table,
    make_conc_table(data_raw, metadata)
  ),
  tar_target(
    conc_table_file,
    {
      fn <- make_filename("analysis", "absolute_conc_table.csv")
      write_csv(conc_table, fn)
      fn
    },
    format = "file"
  ),
  
  # Plot of median dia intensity
  tar_target(
    dia_intensity_plot,
    ggsave(make_filename("analysis", "median_dia_intensity.pdf"),
           plot_median_intensity_dia(data_raw, metadata),
           height = 6, width = 6),
    format = "file"
  ),
  
  # Save paired correlations plot
  tar_target(
    paired_corr_raw_file,
    ggsave(make_filename("qc", "paired_corr_raw.pdf"),
           make_paired_corr_barplot(qc_raw, metadata, facet_method = TRUE,
                                    add_random_pairs = NULL, col_by = "detectability"),
           height = 6, width = 10),
    format = "file"
  ),
  tar_target(
    paired_corr_abd_file,
    {
      set.seed(123)
      ggsave(make_filename("qc", "paired_corr_abd.pdf"),
             make_paired_corr_barplot(qc_abd, metadata, facet_method = TRUE,
                                      add_random_pairs = data_abd, col_by = "method") &
               theme(legend.position = "none"),
             height = 6, width = 6)
    },
    format = "file"
  ),
  
  # Save plots for CVs
  tar_target(
    cv_barplot_raw,
    ggsave(make_filename("qc", "cv_barplot_raw.pdf"),
           make_cv_barplot(qc_raw, metadata),
           height = 6, width = 9),
    format = "file"
  ),
  tar_target(
    cv_barplot_pqn_complete,
    ggsave(make_filename("qc", "cv_barplot_pqn_complete.pdf"),
           make_cv_barplot(qc_pqn, metadata),
           height = 6, width = 9),
    format = "file"
  ),
  # And a version for pqn with all available proteins per sampletype and individual (not only complete ones)
  tar_target(
    cv_barplot_pqn_all,
    ggsave(make_filename("qc", "cv_barplot_pqn_all.pdf"),
           make_cv_barplot(qc_pqn, metadata, only_complete = FALSE),
           height = 6, width = 9),
    format = "file"
  ),
  # CV per method and sampletype, merging individuals
  tar_target(
    cv_barplot_abd_method_mini,
    ggsave(make_filename("qc", "cv_barplot_abd_method_mini.pdf"),
           make_cv_barplot2(qc_abd, "top", TRUE, metadata),
           height = 5, width = 4.5),
    format = "file"
  ),
  
  # Also save tables summarising how many proteins have CVs
  tar_target(
    cv_summary_table,
    make_cv_summary_table(qc_raw, qc_pqn, metadata)
  ),
  tar_target(
    cv_summary_table_file,
    {
      fn <- make_filename("qc", "cv_summary_table.csv")
      write_csv(cv_summary_table, fn)
      fn
    },
    format = "file"
  ),
  
  # Compare HPA concentrations with ours
  tar_target(
    conc_hpa_vs_plasma,
    ggsave(make_filename("qc", "conc_hpa_vs_plasma.pdf"),
           plot = wrap_plots(make_conc_comp_plots(data_raw, metadata)$hpa_plasma$plt[c(1, 3, 2, 4)]) +
             plot_annotation(tag_levels = "a"),
           height = 8, width = 7.5),
    format = "file"
  ),
  
  # Compare DBS concentrations with plasma
  tar_target(
    conc_plasma_vs_dbs,
    ggsave(make_filename("qc", "conc_plasma_vs_dbs.pdf"),
           plot = wrap_plots(make_conc_comp_plots(data_raw, metadata)$sampletype$plt) +
             plot_annotation(tag_levels = "a"),
           height = 4, width = 7.5),
    format = "file"
  ),
  # and a combined version
  tar_target(
    conc_hpa_vs_plasma_vs_dbs,
    {
      plts <- make_conc_comp_plots(data_raw, metadata)
      plts_comb <- wrap_plots(
        wrap_plots(plts$sampletype$plt, axis_titles = "collect"),
        wrap_plots(plts$hpa_plasma$plt[[1]] + labs(title = NULL),
                   plts$hpa_plasma$plt[[3]] + labs(title = NULL),
                   axis_titles = "collect"),
        wrap_plots(plts$hpa_plasma$plt[c(2, 4)], axis_titles = "collect"),
        ncol = 1
      ) + plot_annotation(tag_levels = "a")
      
      ggsave(make_filename("qc", "conc_comparisons.pdf"),
             plot = plts_comb, height = 12, width = 7.5)
    },
    format = "file"
  ),
  
  # Run some linear regression on protein vs clinical variables
  tar_target(
    lr_preclin_raw,
    {
      sapply(c("age_num", "sex", "medicine", "herbal", "nicotine", "sample2centrifuge",
               "centrifuge2freezer", "sample2freezer", "time_centrifugation"), function(varname) {
        data_raw %>% filter_det(metadata, 75, 75) %>% remove_repl(metadata) %>%
          run_linreg(metadata = metadata, predictor = varname,
                     covariates = NULL, stratify_by = "sampletype",
                     p_adj_method = "fdr") %>%
          mutate(response = varname)
        
      }, simplify = FALSE, USE.NAMES = TRUE) %>%
        bind_rows()
    }
  ),
  tar_target(
    lr_preclin_pqn,
    {
      sapply(c("age_num", "sex", "medicine", "herbal", "nicotine", "sample2centrifuge",
               "centrifuge2freezer", "sample2freezer", "time_centrifugation"), function(varname) {
        data_pqn %>% remove_repl(metadata) %>%
          run_linreg(metadata = metadata, predictor = varname,
                     covariates = NULL, stratify_by = "sampletype",
                     p_adj_method = "fdr") %>%
          mutate(response = varname)
        
      }, simplify = FALSE, USE.NAMES = TRUE) %>%
        bind_rows()
    }
  ),
  # Save a plot of associations
  tar_target(
    lr_preclin_raw_betaplot,
    ggsave(filename = make_filename("analysis", "linreg_betabeta_raw.pdf"),
           plot = (make_betabeta_plot(lr_preclin_raw, "sex", .05, paired_cor = qc_raw$corr) +
                     labs(title = "Sex")) +
             (make_betabeta_plot(lr_preclin_raw, "age_num", .05, paired_cor = qc_raw$corr) +
                labs(title = "Age")) +
             plot_layout(axis_titles = "collect", guides = "collect"),
           height = 4, width = 8),
    format = "file"
  ),
  tar_target(
    lr_preclin_pqn_betaplot,
    ggsave(filename = make_filename("analysis", "linreg_betabeta_pqn.pdf"),
           plot = (make_betabeta_plot(lr_preclin_pqn, "sex", .05, paired_cor = qc_pqn$corr,
                                      lbl_quadr = c(5, 0, 3, 1), lbl_size = 3) +
                     labs(title = "Sex")) +
             (make_betabeta_plot(lr_preclin_pqn, "age_num", .05, paired_cor = qc_pqn$corr,
                                 lbl_quadr = c(4, 0, 4, 2), lbl_size = 3) +
                labs(title = "Age")) +
             plot_layout(axis_titles = "collect", guides = "collect"),
           height = 4, width = 8),
    format = "file"
  ),
  
  # Compare correlations between sampletypes, IQRs and CVs between secretome location clusters
  tar_target(
    cor_vs_secretome,
    ggsave(filename = make_filename("analysis", "cor_vs_secretome.pdf"),
           plot = plot_cor_vs_secr(qc_pqn$corr, metadata),
           height = 4.3, width = 6.5),
    format = "file"
  ),
  # Correlation plot with p-values from wilcoxon rank-sum test
  tar_target(
    cor_vs_secretome_p,
    ggsave(filename = make_filename("analysis", "cor_vs_secretome_w_p.pdf"),
           plot = plot_cor_vs_secr(qc_pqn$corr, metadata, add_p = TRUE),
           height = 4.3, width = 8),
    format = "file"
  ),
  
  # Differential abundance with anchor shift
  # Get anchors
  tar_target(
    abd_anchors,
    get_logfc_anchors(remove_repl(data_abd, metadata), metadata)
  ),
  tar_target(
    da_abd_anchor,
    run_limma(get_anchor_shift_data(remove_repl(data_abd, metadata), metadata, abd_anchors),
              metadata, cutoffs = c(-1, 1),
              categs = c("Higher in plasma", "Similar levels", "Higher in DBS"),
              make_plots = TRUE, plot_suffix = "_abd_anchor")
  ),
  
  # Compare logfc distributions before and after anchor shift
  tar_target(
    compare_logfc_anchor,
    ggsave(filename = make_filename("analysis", "logFC_compare_anchor.pdf"),
           wrap_plots(
             plot_logfc(abd_anchors, by = "panel"),
             plot_logfc(da_abd_anchor$results %>%
                          left_join(abd_anchors %>% select(name = protein, panel), by = "name"),
                        by = "panel") +
               theme(axis.text.y = element_blank()),
             axis_titles = "collect"
           ) + plot_annotation(tag_levels = "a"),
           height = 4, width = 8),
    format = "file"
  ),
  tar_target(
    cluster_table_anchor,
    make_cluster_table(data_abd %>% remove_repl(metadata),
                       metadata, da_abd_anchor)
  ),
  tar_target(
    cluster_plot_anchor,
    {
      plt <- make_cluster_plot(cluster_table_anchor)
      write_pdf_barplots(plt, "analysis", "cluster_plot_anchor.pdf")
    },
    format = "file"
  ),
  tar_target(
    logfc_categs_anchor,
    ggsave(make_filename("analysis", "logfc_categs_anchor.pdf"),
           plot_logfc_categs(da_abd_anchor, n = 1024, fill = TRUE, labels = TRUE,
                             symm_x = 0, fill_col = c("#a6cee3", "grey90", "#FB9A99"),
                             labels_x = c(-5, 0, 5), labels_y = c(.1, .25, .1)),
           height = 4, width = 8),
    format = "file"
  ),
  tar_target(
    volcano_abd_anchor,
    ggsave(filename = make_filename("analysis", "volcano_abd_anchor.pdf"),
           plot = make_volcano_plot(da_abd_anchor$results, logFC, adj_p),
           height = 4, width = 4.5),
    format = "file"
  ),
  tar_target(
    volcano_abd_anchor_per_method,
    ggsave(filename = make_filename("analysis", "volcano_abd_anchor_per_method.pdf"),
           plot = make_volcano_plot(da_abd_anchor$results, logFC, adj_p, facet_by = method),
           height = 8, width = 9),
    format = "file"
  ),
  # Combined volcano and density with classifications
  tar_target(
    volc_dens_abd_anchor,
    ggsave(filename = make_filename("analysis", "volc_dens_abd_anchor.pdf"),
           plot = make_dens_volc_plot(da_abd_anchor, metadata),
           height = 8, width = 4.5),
    format = "file"
  ),
  # DA deduplicated
  tar_target(
    dedupl_anchors,
    data_abd %>% remove_repl(metadata) %>%
      select(-all_of(dupl_df$protein)) %>%
      get_logfc_anchors(metadata)
  ),
  tar_target(
    da_dedupl,
    data_abd %>% remove_repl(metadata) %>%
      select(-all_of(dupl_df$protein)) %>%
      get_anchor_shift_data(metadata, dedupl_anchors) %>%
      run_limma(metadata, cutoffs = c(-1, 1),
                categs = c("Higher in plasma", "Similar levels", "Higher in DBS"),
                make_plots = FALSE)
  ),
  tar_target(
    cluster_table_dedupl,
    make_cluster_table(data_abd %>% remove_repl(metadata) %>%
                         select(-all_of(dupl_df$protein)),
                       metadata, da_dedupl)
  ),
  tar_target(
    cluster_plot_dedupl,
    {
      plt <- make_cluster_plot(cluster_table_dedupl)
      write_pdf_barplots(plt, "analysis", "cluster_plot_dedupl.pdf")
    },
    format = "file"
  ),
  
  # Low vs high detectability analyses
  # Find proteins with high detectability in one but low in the other sample type
  tar_target(
    prot_dbs,
    data_raw %>% filter_det(metadata, det_plasma = -25, det_dbs = 75) %>% select(-samples) %>% colnames()
  ),
  tar_target(
    prot_pla,
    data_raw %>% filter_det(metadata, det_plasma = 75, det_dbs = -25) %>% select(-samples) %>% colnames()
  ),
  # A chord diagram version
  tar_target(
    prot_hpa_clust_chord,
    {
      fn <- make_filename("analysis", "protein_hpa_chord.pdf")
      pdf(file = fn, onefile = TRUE, height = 8, width = 8)
      # Adjust margins to fit sector names within figure
      par(mar = c(5, 5, 5, 5), xpd = NA)
      circos.par(canvas.xlim = c(-1.4, 1.4),
                 canvas.ylim = c(-1.4, 1.4),
                 track.margin = c(0.005, 0.005))
      plot_prot_hpa_circos(data_pqn, prot_pla, prot_dbs, metadata)
      dev.off()
      fn
    },
    format = "file"
  ),
  
  # Plot of blood concentrations (from HPA) of the proteins in the different detectability categories
  tar_target(
    blood_conc_plot,
    ggsave(make_filename("analysis", "blood_conc_plot.pdf"),
           plot_blood_conc(data_pqn, prot_dbs = prot_dbs, prot_pla = prot_pla, metadata),
           height = 4, width = 5),
    format = "file"
  ),
  tar_target(
    blood_conc_wilcox,
    test_blood_conc(data_pqn, prot_dbs, prot_pla, metadata)
  ),
  tar_target(
    blood_conc_plot2,
    ggsave(make_filename("analysis", "blood_conc_plot2.pdf"),
           plot_blood_conc2(data_raw, metadata, data_pqn, prot_pla, prot_dbs),
           height = 6, width = 6),
    format = "file"
  ),
  tar_target(
    blood_conc_wilcox2,
    test_blood_conc2(data_raw, metadata, data_pqn, prot_pla, prot_dbs)
  ),
  
  # Plot absolute concentrations
  tar_target(
    ranked_conc_plot,
    write_ranked_conc_plots(conc_table %>% mutate(unit = str_replace(unit, "_", "/"))),
    format = "file"
  ),
  
  # Look at duplicated proteins
  tar_target(
    dupl_df,
    make_dupl_df(metadata)
  ),
  # Upset between methods
  tar_target(
    dupl_upset,
    ggsave(filename = make_filename("qc", "dupl_upset.pdf"),
           plot = plot_dupl_prot_upset(dupl_df),
           height = 5, width = 6),
    format = "file"
  ),
  tar_target(
    dupl_corr,
    calc_dupl_prot_corr(data_pqn, metadata, dupl_df)
  ),
  # Correlations vs logFC differences
  tar_target(
    dupl_corr_fc_plot,
    ggsave(make_filename("qc", "dupl_corr_fc.pdf"),
           make_dupl_prot_corr_fc_plot(dupl_corr, metadata, dupl_df, da_abd_anchor),
           height = 9, width = 8.5),
    format = "file"
  ),
  # Table summarising the plot
  tar_target(
    dupl_corr_fc_table,
    make_dupl_prot_corr_tbl(dupl_corr, da_abd_anchor)
  ),
  
  # Protein modules using WGCNA
  tar_target(
    wgcna,
    {
      set.seed(123)
      run_wgcna(data_pqn, metadata)
    }
  ),
  # Save dendrograms + colour plots
  tar_target(
    wgcna_dendro,
    {
      fn <- make_filename("analysis", "wgcna_dendro.pdf")
      pdf(file = fn, onefile = TRUE, height = 4, width = 4)
      plot_wgcna_dendro(wgcna)
      dev.off()
      fn
    },
    format = "file"
  ),
  
  tar_target(
    wgcna_size_plot,
    ggsave(make_filename("analysis", "wgcna_module_sizes.pdf"),
           plot_wgcna_sizes(wgcna), height = 3, width = 8),
    format = "file"
  ),
  tar_target(
    wgcna_sampletype_cor_plot,
    ggsave(make_filename("analysis", "wgcna_sampletype_cor.pdf"),
           plot_wgcna_sampletype_cor(wgcna, qc_pqn), height = 3, width = 8),
    format = "file"
  ),
  tar_target(
    wgcna_blood_conc_plot,
    ggsave(make_filename("analysis", "wgcna_blood_conc.pdf"),
           plot_wgcna_blood_conc(wgcna, metadata), height = 3, width = 8),
    format = "file"
  ),
  tar_target(
    wgcna_hba_cor_plot,
    ggsave(make_filename("analysis", "wgcna_hba_cor.pdf"),
           plot_wgcna_hba1_cor(wgcna, hba_cor), height = 3, width = 8),
    format = "file"
  ),
  
  # Module quality and preservation
  tar_target(
    wgcna_module_pres,
    get_wgcna_preservation(data_pqn, metadata, wgcna, spl = .5, n_perm = 200)
  ),
  tar_target(
    wgcna_mp_plots,
    {
      fn_qual <- make_filename("analysis", "wgcna_module_quality.pdf")
      fn_pres <- make_filename("analysis", "wgcna_module_preservation.pdf")
      
      plts <- plot_wgcna_preservation(wgcna_module_pres)
      
      ggsave(fn_qual, plts$quality, height = 4, width = 8)
      ggsave(fn_pres, plts$preservation, height = 4, width = 8)
      
      c(fn_qual, fn_pres)
    }
  ),
  # combine dendrograms and module quality/preservation plots into one
  tar_target(
    wgcna_dendro_mp_plots,
    {
      # Catch dendrograms as grobs and draw as ggplot2 objects
      dendro <- wgcna %>%
        mutate(plt = map(wgcna, function(x) {
          as.grob(function() {plotDendroAndColors(dendro = x$dendrograms[[1]], colors = x$colors$col,
                                                  main = sampletype, dendroLabels = FALSE,
                                                  groupLabels = "", sub = "", marAll = c(0, 0, 0, 0))})
        })) %>% pull(plt)
      
      mp_plts <- plot_wgcna_preservation(wgcna_module_pres)
      
      plt <- wrap_plots(ggdraw(dendro[[1]]), plot_spacer(), ggdraw(dendro[[2]]),
                        widths = c(1, .125, 1), nrow = 1) /
        (mp_plts$quality & labs(title = NULL)) /
        (mp_plts$preservation & labs(title = NULL)) +
        plot_annotation(tag_levels = "a")
      
      ggsave(make_filename("analysis", "wgcna_dendro_pres.pdf"), plt,
             height = 12, width = 8)
    },
    format = "file"
  ),
  
  # Table of paired assay module agreement
  tar_target(
    wgcna_dupl_prot,
    make_wgcna_paired_prot_table(wgcna, dupl_corr)
  ),
  
  # Save alluvial plot of protein overlap between modules
  tar_target(
    wgcna_alluvial,
    ggsave(filename = make_filename("analysis", "wgcna_alluvial.pdf"),
           plot = plot_wgcna_alluvial(wgcna),
           height = 8, width = 6),
    format = "file"
  ),
  
  # Save heatmaps of modules HPA annotation composition
  tar_target(
    wgcna_hpa_hm,
    {
      # One per category and sample type
      cats <- metadata$prot_info %>% select(contains("secretome"), contains("cluster")) %>%
        colnames()
      plts <- sapply(cats, function(x) {
        plot_wgcna_hpa_hm(wgcna, metadata, x, border_col = "grey25") +
          labs(title = x %>% str_replace_all("_", " ") %>% str_to_sentence())
      })
      
      # Save to multi-page pdf with different page sizes for square-ish cells
      write_pdf_multi(plts, "analysis", "wgcna_hpa_hm.pdf",
                      heights = c(3, 5, 3, 9.5, 5, 7.5, 10),
                      widths = c(10.5, 10, 9, 9.5, 9, 10, 8.5))
    },
    format = "file"
  ),
  # Fisher test of HPA categories in modules
  tar_target(
    wgcna_fisher,
    {
      # One per HPA expresion category
      cats <- metadata$prot_info %>% select(contains(c("secret", "cluster"))) %>% colnames()
      sapply(cats, function(x) {
        test_wgcna_hpa(wgcna, metadata, category = x)
      }, simplify = FALSE, USE.NAMES = TRUE)
    }
  ),
  # Save files of category p-values (cluster p-values in the big table)
  tar_target(
    wgcna_fisher_p,
    {
      pcat <- lapply(wgcna_fisher, function(x) {
        x %>% select(sampletype, p_cat) %>% unnest(p_cat)
      }) %>% bind_rows()
      
      fn <- c(make_filename("analysis", "wgcna_fisher_categories.csv"))
      
      write_csv(pcat, fn)
      # write_csv(pclust, fn[2])
      
      fn
    },
    format = "file"
  ),
  # Heatmap with only HPA categories with at least one FDR < 0.05
  tar_target(
    wgcna_hpa_hm_fdr_filter,
    {
      pclust <- lapply(wgcna_fisher, function(x) {
        x %>% select(sampletype, p_clust) %>% unnest(p_clust)
      }) %>% bind_rows() %>% ungroup()
      
      ggsave(filename = make_filename("analysis", "wgcna_hpa_hm_fdr_filter.pdf"),
             plot = plot_wgcna_hpa_hm_all(wgcna, metadata, pclust, border_col = "grey25"),
             height = 13, width = 7)
    },
    format = "file"
  ),
  
  # Table of module sizes
  tar_target(
    wgcna_module_table,
    make_wgcna_module_table(wgcna, metadata, wgcna_module_pres, qc_raw, qc_pqn)
  ),
  
  # Correlate wgcna modules and sample characteristics
  tar_target(
    wgcna_trait_cor,
    correlate_wgcna_traits(wgcna, metadata)
  ),
  tar_target(
    wgcna_trait_hm,
    ggsave(make_filename("analysis", "wgcna_trait_cor.pdf"),
           plot_wgcna_trait_cor(wgcna_trait_cor),
           height = 3, width = 10),
    format = "file"
  ),
  
  # Prediction using ML
  # sampletype and variables to map over
  tar_target(
    ml_map,
    apply(expand.grid(st = c("DBS", "Plasma"), pv = c("sex")),
          1, unlist, simplify = FALSE)
  ),
  # Make nested CV splits that will be shared between all models (for sex)
  tar_target(
    nested_splits_sex,
    {
      data_abd %>% remove_repl(metadata) %>%
        add_metadata(metadata, c(sampletype, sex), long_out = FALSE) %>%
        filter(sampletype == "DBS") %>% select(-sampletype) %>%
        get_shared_splits(nested_cv(outside = vfold_cv(v = 4, strata = sex),
                                    inside = vfold_cv(v = 4, strata = sex)))
    }
  ),
  # Make models
  tar_target(
    ml_models_sex,
    make_ml_model_ncv(data_abd, metadata, ml_map, nested_splits_sex,
                      model = "rand_forest", mtry = tune(), min_n = tune(), trees = 101),
    pattern = map(ml_map),
    iteration = "list"
  ),
  # Predict on the other sample type
  tar_target(
    opposite_pred,
    predict_ml_models(data_abd, metadata, ml_models_sex)
  ),
  # Make and save AUC plots
  tar_target(
    opposite_auc,
    comp_auc(opposite_pred)
  ),
  # Get accuracies for binary classifications, adjusting the classification threshold using Youden's J index
  tar_target(
    opposite_acc,
    comp_accuracy(opposite_pred)
  ),
  # Get some stability estimates for the performance metrics using bootstrapping
  tar_target(
    ml_stab_sex,
    lapply(ml_models_sex, function(x) {
      params <- x$model$fit$tune_selected
      vars_in <- c("st" = x$sampletype, "pv" = x$var)
      
      bootstrap_ml_models(data_abd, metadata, list(vars_in), b = 200,
                          verbose = FALSE,
                          model = "rand_forest", trees = 101,
                          mtry = params$mtry, min_n = params$min_n)
    })
  ),
  tar_target(
    ml_ci_sex,
    calc_boot_ci(ml_stab_sex, ci = .95)
  ),
  
  # Make plots with AUC, accuracy + confusion, and variable importance for sex prediction
  tar_target(
    ml_plots,
    ggsave(make_filename("analysis", "ml_plots.pdf"),
           plot_ml_plots("sex", ml_models_sex, opposite_pred, opposite_auc, opposite_acc, metadata, conc_table),
           # height = 11, width = 8.75),
           height = 10.75, width = 9),
    format = "file"
  ),
  
  # Correlate feature importance between models of the same variable
  tar_target(
    ml_varimp_corr,
    correlate_ml_varimp(ml_models_sex)
  ),
  # Overlap of top k most important variables between models of the same variable
  tar_target(
    ml_varimp_overlap,
    overlap_ml_varimp(ml_models_sex, metadata, top_k = 25)
  ),
  
  # Correlation with HBA1 for hematocrit effect
  tar_target(
    hba_cor,
    correlate_hba(data_raw, metadata)
  ),
  tar_target(
    hba_cor_plot,
    ggsave(make_filename("qc", "HBA1_correlation.pdf"),
           plot_hba_cor(hba_cor, metadata)$scatter,
           height = 5, width = 5),
    format = "file"
  ),
  
  # Median values for supplementary data
  tar_target(
    prot_median_values,
    get_median_conc_all(data_raw, data_pqn, data_abd, metadata)
  ),
  
  # Inter-day CVs from DIA and NULISA (calculated externally on new data)
  tar_target(
    inter_cv,
    read_csv("../../Data/external/inter_day_cv.csv", show_col_types = FALSE)
  ),
  
  # Big spreadsheet for different tables
  tar_target(
    big_table_file,
    write_big_table(metadata = metadata,
                    median_values = prot_median_values,
                    qc_raw = qc_raw, qc_pqn = qc_pqn,
                    hba_cor = hba_cor,
                    inter_cv = inter_cv,
                    da_results = da_abd_anchor,
                    corr_results = qc_raw$corr,
                    conc_table = conc_table,
                    colnames_abd = colnames(data_abd),
                    prot_plasma = prot_pla, prot_dbs = prot_dbs,
                    assoc_results = lr_preclin_pqn,
                    dupl_corr = dupl_corr,
                    wgcna_results = wgcna,
                    wgcna_fisher = wgcna_fisher,
                    wgcna_module_tbl = wgcna_module_table,
                    wgcna_trait_cor = wgcna_trait_cor),
    format = "file"
  ),
  
  # Package versions
  tar_target(
    pkg_versions,
    sapply(sort(names(sessionInfo()$otherPkgs)), getNamespaceVersion)
  )
)
