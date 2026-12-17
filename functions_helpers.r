### Helper functions

# Make file name for results file
make_filename <- function(results_dir = "", name = "", add_time = TRUE) {
  paste0(paste0("../results/", results_dir, "/"),
         ifelse(add_time,
                paste0(format(Sys.time(), "%Y-%m-%d_%H%M%S"), "_"),
                ""),
         name)
}

# Adding metadata to protein data through joining
add_metadata <- function(data_in, metadata,
                         samp_cols = NULL, prot_cols = NULL,
                         long_in = FALSE, long_out = TRUE,
                         names_to = "name", values_to = "value",
                         join_samp = "samples", join_prot = names_to) {
  # data_in, protein values with column for sample names ("samples")
  # metadata, list containing protein and sample metadata data frames
  # long_in, logical indicating if data_in is long format or not
  # long_out, logical indicating if the output should be in long format.
  # If TRUE, names_to and values_to are not reflected in the output and any
  # columns from the protein metadata are dropped.
  # samp_cols, columns from sample metadata to add (tidy input)
  # prot_cols, columns from protein metadata to add (tidy input)
  # names_to,values_to, values for the arguments of the same names in pivot_longer()
  # join_samp,join_prot, names of columns to use for joining with sample and protein metadata
  
  # Return value: long format data with added columns from metadata
  
  if (!long_in) {
    data_in <- pivot_longer(data_in, -samples, names_to = names_to, values_to = values_to)
  }
  
  if (!quo_is_null(enquo(samp_cols))) {
    data_in <- left_join(data_in, select(metadata$samp_info, samples, {{samp_cols}}),
                         by = setNames("samples", join_samp))
  }
  
  if (!quo_is_null(enquo(prot_cols))) {
    data_in <- left_join(data_in, select(metadata$prot_info, protein, {{prot_cols}}),
                         by = setNames("protein", join_prot))
  }
  
  if (!long_out) {
    samp_cols_str <- colnames(select(metadata$samp_info, {{samp_cols}}))
    data_in <- pivot_wider(data_in, id_cols = all_of(c(join_samp, samp_cols_str)),
                           names_from = all_of(names_to), values_from = all_of(values_to))
  }
  
  return(data_in)
}

# Remove replicate samples (merge or keep one)
remove_repl <- function(data_in, metadata, strategy = c("a", "b", "c", "mean")) {
  # strategy, length one character vector specifying strategy, keep a, b, or c, or take mean of the three
  
  stopifnot(strategy[1] %in% c("a", "b", "c", "mean"))
  
  data_in %>%
    add_metadata(metadata, c(replicate, samplenum, sampletype)) %>%
    (function(x) {
      if (strategy[1] != "mean") {
        # Take one of the replicates
        to_keep <- str_detect(x[["samples"]], paste0("-", strategy[1], "$")) | !x[["replicate"]]
        filter(x, to_keep)
        
      } else {
        to_keep <- str_detect(x[["samples"]], paste0("-a$")) | !x[["replicate"]]
        # Take mean (per sampletype and individual)
        mutate(x, value = mean(value, na.rm = TRUE),
               .by = c(name, sampletype, samplenum)) %>%
          # For replicates, keep values only for one (they are now the same for all three)
          # (do this to preserve the sample name with the -a label, to be able to match with sample metadata)
          filter(to_keep)
      }
    })() %>%
    pivot_wider(id_cols = samples, names_from = name, values_from = value)
  
}

# Filter data for detectability
filter_det <- function(data_in, metadata, det_plasma, det_dbs) {
  # det_plasma, det_dbs, thresholds for detectability for plasma and dbs
  # (positive for larger than or equal to, negative for less than or equal to)
  prot_to_include <- metadata$prot_info %>%
    # Make sure the proteins exist in the data
    filter(protein %in% colnames(data_in)) %>%
    filter(if (det_plasma <= 0) detectability_plasma <= abs(det_plasma)
           else detectability_plasma >= det_plasma) %>%
    filter(if (det_dbs <= 0) detectability_dbs <= abs(det_dbs)
           else detectability_dbs >= det_dbs) %>%
    pull(protein)
  
  data_in %>% select(samples, !!prot_to_include)
}

# Filter data for quantitative assays (and DIA)
get_quant_prot <- function(data_in, metadata) {
  data_in %>%
    add_metadata(metadata, prot_cols = unit) %>%
    filter(unit %in% c("LFQ", "pmol_ul", "pg/mL")) %>%
    pivot_wider(id_cols = samples, names_from = name, values_from = value)
}

# dplyr slice_min and slice_max combined
slice_both <- function(x, order_by, n_min, n_max, prop_min, prop_max,
                       by = NULL, with_ties = TRUE, na_rm = TRUE) {
  bind_rows(
    slice_min(x, order_by = {{order_by}}, n = n_min, prop = prop_min,
              by = {{by}}, with_ties = with_ties, na_rm = na_rm),
    slice_max(x, order_by = {{order_by}}, n = n_max, prop = prop_max,
              by = {{by}}, with_ties = with_ties, na_rm = na_rm)
  )
}

# Global theme for plots
plot_theme <- function(text_size = 14, base_theme = theme_bw()) {
  base_theme +
    theme(axis.title = element_text(size = text_size, colour = "black"),
          axis.text = element_text(size = text_size, colour = "black"),
          legend.title = element_text(size = text_size, colour = "black"),
          legend.text = element_text(size = text_size, colour = "black"))
}

# Saving a pdf with pages of different sizes (to keep bar height constant)
# (assumes that the barplot has the categories in the y axis)
write_pdf_barplots <- function(plt, results_folder, filename,
                               margin_updown = 1.9,
                               bar_height = 0.4,
                               width = 28, unit = "cm") {
  # plt, list where each element is a ggplot object
  
  fn <- vector("character", length(plt))
  # Save plots in separate PDFs to control the size of each page
  for (i in seq_along(plt)) {
    fn[i] <- make_filename(results_folder, paste0(i, "_", filename))
    ggsave(filename = fn[i], plot = plt[[i]],
           # Set height to make bars the same size in all plots
           # (1.9 cm space above and below bars, 0.4 cm per bar, 10% of bar height between each bar)
           height = margin_updown + bar_height * nrow(plt[[i]]@data) +
             bar_height * 0.1 * (nrow(plt[[i]]@data) - 1),
           width = width, unit = unit)
  }
  
  # Combine the PDFs into one
  fn_combine <- make_filename(results_folder, filename)
  pdf_combine(input = fn, output = fn_combine)
  file.remove(fn)
  
  # Return final filename
  fn_combine
}

# Saving a pdf with pages of different sizes, but general
write_pdf_multi <- function(plt, results_folder, filename,
                            heights = 7, widths = 7, unit = "in") {
  # heights,widths, vectors of figure heights and widths. Recycled if one value, otherwise must be same
  # length as the plt list
  
  if (length(heights) == 1) {
    heights <- rep(heights, length(plt))
  }
  stopifnot(length(heights) == length(plt))
  
  if (length(widths) == 1) {
    widths <- rep(widths, length(plt))
  }
  stopifnot(length(widths) == length(plt))
  
  fn <- vector("character", length(plt))
  # Save plots in separate PDFs to control the size of each page
  for (i in seq_along(plt)) {
    fn[i] <- make_filename(results_folder, paste0(i, "_", filename))
    ggsave(filename = fn[i], plot = plt[[i]],
           height = heights[i], width = widths[i], unit = unit)
  }
  
  # Combine the PDFs into one
  fn_combine <- make_filename(results_folder, filename)
  pdf_combine(input = fn, output = fn_combine)
  file.remove(fn)
  
  # Return final filename
  fn_combine
  
}