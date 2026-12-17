### Functinos for ML analysis

# Make nested CV splits thaht will be shared between all models (keep only sample nums)
get_shared_splits <- function(data_in, nested_split) {
  spl_def <- rlang::enquo(nested_split)
  spl_fun <- rlang::call_modify(spl_def, data = data_in)
  spl <- rlang::eval_tidy(spl_fun)
  
  # Go through each split and inner split and get the sample numbers
  spl$splits <- lapply(spl$splits, function(x) {
    str_remove(x$data$samples[x$in_id], "Plasma-|DBS-")
  })
  spl$inner_resamples <- lapply(spl$inner_resamples, function(x) {
    lapply(x$splits, function(y) {
      str_remove(y$data$samples[y$in_id], "Plasma-|DBS-")
    })
  })
  return(spl)
}

# Prediction using nested CV
# vars_in, list containing a vector with sample type to use ('st') and variable to predict ('pv')
# nested_splits, output from rsample::nested_cv to use the same splits in the plasma and DBS models
# model, the model to use with tidy_ml_nested
# ..., passed to tidy_ml_nested (parameters to tune)
make_ml_model_ncv <- function(data_in, metadata, vars_in, nested_splits, model, weight_fun = NULL, ...) {
  prots <- intersect(colnames(data_in), metadata$prot_info$protein)
  stype <- unname(vars_in[[1]]["st"]); pred_var <- unname(vars_in[[1]]["pv"])
  
  # Data with sample info
  d_in <- data_in %>% remove_repl(metadata) %>%
    add_metadata(metadata, c(sampletype, all_of(pred_var))) %>%
    pivot_wider(id_cols = c(samples, sampletype, all_of(pred_var)),
                names_from = name, values_from = value) %>%
    filter(sampletype == stype) %>%
    select(-sampletype)
  
  # Make the splits with the correct data
  spl <- nested_cv(d_in, outside = vfold_cv(v = 4, strata = rlang::as_name(enquo(pred_var))),
                   inside = vfold_cv(v = 4, strata = rlang::as_name(enquo(pred_var))))
  # Find the indices of the sample numbers in the shared splits and substitute indices from nested_cv
  spl$splits <- map2(spl$splits, nested_splits$splits, function(old, shared) {
    old_nums <- str_remove(old$data$samples, "Plasma-|DBS-")
    new_ind <- match(shared, old_nums)
    
    old$in_id <- as.integer(new_ind)
    # Add sample IDs as an element to exclude from the data
    old$samples <- old$data$samples
    old$data <- old$data %>% select(-samples)
    return(old)
  })
  spl$inner_resamples <- mapply(function(old, shared, outer_data) {
    old$splits <- map2(old$splits, shared, function(old_inner, shared_inner) {
      # Use data with the new indices
      old_inner$data <- outer_data$data[outer_data$in_id, ]
      
      old_nums <- str_remove(outer_data$samples[outer_data$in_id], "Plasma-|DBS-")
      new_ind <- match(shared_inner, old_nums)
      
      old_inner$in_id <- as.integer(new_ind)
      return(old_inner)
    })
    
    return(old)
    
  }, spl$inner_resamples, nested_splits$inner_resamples, spl$splits, SIMPLIFY = FALSE)
  
  model <- d_in %>%
    select(!!pred_var, !!prots) %>%
    # Nested cross-validation (4CV-4CV)
    tidy_ml_nested(
      response = !!pred_var, nested_split = spl,
      final_fun = vfold_cv(v = 4, strata = rlang::as_name(enquo(pred_var))),
      # model = "boost_tree", trees = 101, min_n = tune(), mtry = tune(),
      # tree_depth = tune(), learn_rate = tune(),
      # model = "rand_forest", trees = 101, min_n = tune(), mtry = tune(),
      # model = "reg_log_reg", penalty = tune(), mixture = tune(),
      model = model,
      # Try 3 values per tuned variable
      tune_grid_args = list(levels = 3),
      # Remove zero-variance variables and scale + center
      preproc_steps = . %>%
        step_zv(all_predictors()) %>%
        step_normalize(all_predictors()),
      rseed = 123, verbose = TRUE,
      weight_fun = weight_fun,
      ... = ...
    )
  
  return(list("model" = model, "sampletype" = stype, "var" = pred_var))
  
}
# Non-nested version
make_ml_models <- function(data_in, metadata, vars_in, model, weight_fun = NULL, ...) {
  prots <- intersect(colnames(data_in), metadata$prot_info$protein)
  stype <- unname(vars_in[[1]]["st"]); pred_var <- unname(vars_in[[1]]["pv"])
  
  # Data with sample info
  d_in <- data_in %>% remove_repl(metadata) %>%
    add_metadata(metadata, c(sampletype, all_of(pred_var))) %>%
    pivot_wider(id_cols = c(samples, sampletype, all_of(pred_var)),
                names_from = name, values_from = value) %>%
    filter(sampletype == stype)
  
  model <- d_in %>%
    select(!!pred_var, !!prots) %>%
    # 75/25 train/test split with 5-fold cv for tuning
    tidy_ml(
      response = !!pred_var, train_test_split = 3/4,
      # model = "boost_tree", trees = 101, min_n = tune(), mtry = tune(),
      # tree_depth = tune(), learn_rate = tune(),
      model = model,
      # Try 3 values per tuned variable
      tune_grid_args = list(levels = 3),
      # Remove zero-variance variables and scale + center
      preproc_steps = . %>%
        step_zv(all_predictors()) %>%
        step_normalize(all_predictors()),
      rseed = 123, verbose = TRUE,
      weight_fun = weight_fun,
      ... = ...
    )
  
  return(list("model" = model, "sampletype" = stype, "var" = pred_var))
}
# Bootstrap resampling for some variability estimates
bootstrap_ml_models <- function(data_in, metadata, vars_in, b = 100, model, weight_fun = NULL,
                                verbose = TRUE, ...) {
  # verbose, logical indicating if the bootstrap progress should be printed (not passed to tidy_ml)
  
  stype <- unname(vars_in[[1]]["st"]); pred_var <- unname(vars_in[[1]]["pv"])
  
  # Make one training-testing split and bootstrap the training samples
  # (both stratified on the response) 
  data_ml <- data_in %>% remove_repl(metadata) %>%
    add_metadata(metadata, c(sampletype, all_of(pred_var)), long_out = FALSE) %>%
    filter(sampletype == stype) %>%
    select(-sampletype)
  
  train_id <- data_ml %>%
    select(samples, all_of(pred_var)) %>%
    # Training IDs as a proportion of all samples without replacement, stratified on the response
    slice_sample(prop = 3/4, replace = FALSE, by = all_of(pred_var)) %>%
    pull(samples)
  
  test_data <- data_ml %>%
    filter(!samples %in% train_id) %>%
    select(-samples)
  
  # Opposite sample type data for prediction
  opp_data <- data_in %>% remove_repl(metadata) %>%
    add_metadata(metadata, c(sampletype, all_of(pred_var)), long_out = FALSE) %>%
    filter(sampletype != stype) %>%
    select(-samples, -sampletype)
  
  # Progress bar if verbose
  if (verbose) {
    pb <- progress_bar$new(
      total = b, format = " Bootstrap sample :current/:total [:bar] :percent Elapsed: :elapsed",
      clear = FALSE
    )
    pb$tick(0)
  }
  
  # Bootstrapping
  bs_runs <- map(1:b, function(i) {
    # Training data is a bootstrap sample of size n with replacement, stratifying on the response
    data_train <- data_ml %>%
      filter(samples %in% train_id) %>%
      slice_sample(prop = 1, replace = TRUE, by = all_of(pred_var)) %>%
      select(-samples)
    
    # Train a model without any split
    md <- tidy_ml(data_train,
                  response = !!pred_var,
                  train_test_split = 0,
                  model = model, preproc_steps = . %>%
                    step_zv(all_predictors()) %>%
                    step_normalize(all_predictors()),
                  verbose = FALSE, weight_fun = weight_fun,
                  ... = ...)
    
    # Test performance on the remaining hold-out set
    md_perf <- predict_tidy_ml(md$fit, test_data, type = "prob")
    md_auc <- comp_auc(list(list(pred = md_perf)))[[1]]$auc$.estimate
    md_acc <- comp_accuracy(list(list(pred = md_perf, var = pred_var)))[[1]]$accuracy
    
    # Also test prediction performance on opposite sample type
    opp_perf <- predict_tidy_ml(md$fit, opp_data, type = "prob")
    opp_auc <- comp_auc(list(list(pred = opp_perf)))[[1]]$auc$.estimate
    opp_acc <- comp_accuracy(list(list(pred = opp_perf, var = pred_var)))[[1]]$accuracy
    
    # Summarise performance
    
    if (verbose) {
      pb$tick()
    }
    
    return(tibble(bs_sample = i,
                  auc = md_auc,
                  accuracy = md_acc,
                  opposite_auc = opp_auc,
                  opposite_accuracy = opp_acc))
  }) %>% bind_rows()
  
  return(list(
    bs_same = bs_runs %>% select(bs_sample, auc, accuracy),
    bs_opp = bs_runs %>% select(bs_sample, auc = opposite_auc, accuracy = opposite_accuracy),
    sampletype = stype, var = pred_var
  ))
}

# Get confidence intervals for the bootstrapped performance estimates
calc_boot_ci <- function(boot_list, ci = .95) {
  lapply(boot_list, function(x) {
    # Same sample type
    ci_auc_same <- quantile(x$bs_same$auc, probs = c(.5 - ci/2, .5 + ci/2))
    ci_acc_same <- quantile(x$bs_same$accuracy, probs = c(.5 - ci/2, .5 + ci/2))
    
    # Opposite sample type
    ci_auc_opp <- quantile(x$bs_opp$auc, probs = c(.5 - ci/2, .5 + ci/2))
    ci_acc_opp <- quantile(x$bs_opp$accuracy, probs = c(.5 - ci/2, .5 + ci/2))
    
    tibble(percent = ci*100,
           metric = c("AUC", "Accuracy", "AUC", "Accuracy"),
           sampletype = c("same", "same", "opposite", "opposite"),
           lower = c(ci_auc_same[1], ci_acc_same[1], ci_auc_opp[1], ci_acc_opp[1]),
           upper = c(ci_auc_same[2], ci_acc_same[2], ci_auc_opp[2], ci_acc_opp[2]))
  })
}

# Perform prediction on opposite sample type
predict_ml_models <- function(data_in, metadata, ml_models) {
  prots <- intersect(colnames(data_in), metadata$prot_info$protein)
  pred_vars <- unique(sapply(ml_models, function(x) x$var))
  
  
  # Data with sample info to predict on
  d_in <- data_in %>% remove_repl(metadata) %>%
    add_metadata(metadata, c(sampletype, all_of(pred_vars))) %>%
    pivot_wider(id_cols = c(samples, sampletype, all_of(pred_vars)),
                names_from = name, values_from = value)
  
  preds <- lapply(ml_models, function(mdl) {
    pred_var <- mdl$var
    stype <- mdl$sampletype
    other_stype <- switch(stype, "DBS" = "Plasma", "Plasma" = "DBS")
    
    if (inherits(mdl$model, "tidy_ml_nested")) {
      ml_output <- mdl$model$fit
    } else {
      ml_output <- mdl$model
    }
    
    # Probabilities if not age
    tp <- ifelse(pred_var == "age_num", "numeric", "prob")
    
    pred <- predict_tidy_ml(ml_output$fit, d_in %>%
                              filter(sampletype == other_stype) %>%
                              select(!!pred_var, !!prots),
                            type = tp)
    
    return(list("pred" = pred, "sampletype" = stype, "var" = pred_var))
  })
}
# Compute ROC AUC
comp_auc <- function(pred_list) {
  lapply(pred_list, function(pred) {
    pred_df <- pred$pred
    
    # If it's a regression there will only be two columns, return NULL
    if (ncol(pred_df) < 3) return(NULL)
    
    # Figure out if it's a binary or multiclass variable and give columns accordingly
    multiclass_var <- ncol(pred_df) > 3
    resp_name <- colnames(pred_df)[ncol(pred_df)]
    
    auc <- if (multiclass_var) {
      roc_auc(pred_df, truth = all_of(resp_name), starts_with(".pred_"))
    } else {
      roc_auc(pred_df, truth = all_of(resp_name), all_of(colnames(pred_df)[1]))
    }
    
    return(list(auc = auc, sampletype = pred$sampletype, var = pred$var))
  })
}

# Calculate accuracy of predictions for binary classification, while selecting a decision threshold using the Youden J index
comp_accuracy <- function(pred_list) {
  # pred_list, list of predictions, needs probabilities!
  
  lapply(pred_list, function(pred) {
    if (ncol(pred$pred) < 3 || ncol(pred$pred) > 3) return(NULL)
    
    resp <- pred$var
    thr <- get_classification_threshold(pred$pred, !!resp, by = .001)
    pred_col <- paste0(".pred_", levels(pred$pred[[resp]])[1])
    
    # Add predicted classes to prediction df
    pred$pred$.pred_class <- make_two_class_pred(pred$pred[[pred_col]], levels = levels(pred$pred[[resp]]),
                                                 threshold = thr)
    
    acc <- accuracy(pred$pred, truth = !!resp, estimate = .pred_class)
    
    # Return accuracy, threshold, and predicted classes
    return(list("accuracy" = acc$.estimate,
                "threshold" = thr, 
                "predicted" = pred$pred$.pred_class))
  })
}
# Plot prediction probabilities in a scatter plot
plot_pred_prob <- function(pred_list, acc_list, add_num = TRUE, add_acc = TRUE, cex = 1) {
  # pred_list, list of predictions from predict_ml_models
  # acc_list, list of accuracies from comp_accuracy
  # add_num, logical indicating if numbers of observations per class should be written, like a confusion matrix
  # add_acc, logical indicating if the accuracies should be written as captions below the plots
  # cex, number used for the 'cex' argument in 'geom_beeswarm' (controlling spread of points)
  
  mapply(function(pred, acc) {
    if (is.null(acc)) return(NULL)
    
    resp <- pred$var
    lvl1 <- levels(pred$pred[[resp]])[1]
    pred_col <- paste0(".pred_", lvl1)
    thr <- acc$thr
    
    if (add_num) {
      # Get limits to center y axis around the threshold, while keeping the breaks <= 1
      # (only if add numbers so they fit in the plotting area nicely)
      max_dist <- max(abs(c(thr - min(pred$pred[[pred_col]]),
                            max(pred$pred[[pred_col]]) - thr)))
      limits <- c(thr - max_dist, thr + max_dist)
      breaks <- if (limits[2] > 1) {
        pretty(c(limits[1], 1), n = 4L)
      } else {
        waiver()
      }
      
      # Calculate numbers of TP/TN/FP/FN
      conf_num <- pred$pred %>%
        mutate(pred_class = acc$predicted) %>%
        summarise(tp = sum(pred_class == lvl1 & get(resp) == lvl1),
                  fp = sum(pred_class == lvl1 & get(resp) != lvl1),
                  tn = sum(pred_class != lvl1 & get(resp) != lvl1),
                  fn = sum(pred_class != lvl1 & get(resp) == lvl1),
                  rownum = 1) %>%
        pivot_longer(-rownum) %>%
        # Add coordinates
        mutate(x = c(.75, 2.25, 2.25, .75),
               y = c(thr + .35 * diff(limits),
                     thr + .35 * diff(limits),
                     thr - .35 * diff(limits),
                     thr - .35 * diff(limits)),
               lbl = paste0(toupper(name), ":\n", value))
      
    }
    
    plt <- ggplot(pred$pred, aes(x = .data[[resp]], y = .data[[pred_col]])) +
      geom_beeswarm(cex = cex) +
      geom_hline(yintercept = thr, linetype = 3) +
      labs(x = paste0(resp, " (truth)"), y = paste0("Predicted probability (", lvl1, ")")) +
      plot_theme(12, theme_classic())
    
    if (add_num) {
      plt <- plt +
        # Make symmetric around threshold
        scale_y_continuous(limits = limits, breaks = breaks) +
        geom_text(aes(x = x, y = y, label = lbl), data = conf_num) +
        # Also add a vertical line to kind of make it look like a confusion matrix
        geom_vline(xintercept = 1.5, linetype = 3)
    }
    if (add_acc) {
      plt <- plt +
        labs(caption = paste0("Accuracy: ", round(acc$accuracy, 2)))
    }
    
    return(plt)
  }, pred_list, acc_list, SIMPLIFY = FALSE, USE.NAMES = TRUE)
}

# Correlate feature importance between models of the same predicted variable
correlate_ml_varimp <- function(ml_models) {
  pred_vars <- unique(sapply(ml_models, function(mdl) mdl$var))
  
  varimp_corr <- sapply(pred_vars, function(pv) {
    models_pv <- ml_models[sapply(ml_models, function(mdl) mdl$var) == pv]
    
    varimp_wide <- lapply(models_pv, function(mdl) {
      if (inherits(mdl$model, "tidy_ml_nested")) {
        ml_output <- mdl$model$fit
      } else {
        ml_output <- mdl$model
      }
      
      ml_output$varimp_data %>%
        select(Variable, Importance) %>%
        rename(!!mdl$sampletype := Importance)
    }) %>%
      reduce(full_join, by = "Variable") %>%
      # Keep those that are not 0 in both
      filter(DBS > 0 & Plasma > 0)
    
    cor(varimp_wide[["DBS"]], varimp_wide[["Plasma"]], method = "spearman")
  }, simplify = FALSE, USE.NAMES = TRUE)
  
  return(varimp_corr)
}

# Get the overlap of the top k most important variables between models predicting the same variable
# (both assay-level and gene-level (method-agnostic) overlap)
overlap_ml_varimp <- function(ml_models, metadata, top_k = 25) {
  pred_vars <- unique(sapply(ml_models, function(mdl) mdl$var))
  prot_to_gene <- metadata$prot_info %>% select(protein, gene)
  
  varimp_overlap <- sapply(pred_vars, function(pv) {
    models_pv <- ml_models[sapply(ml_models, function(mdl) mdl$var) == pv]
    
    # Assay-level top k
    top_vars <- lapply(models_pv, function(mdl) {
      if (inherits(mdl$model, "tidy_ml_nested")) {
        ml_output <- mdl$model$fit
      } else {
        ml_output <- mdl$model
      }
      
      ml_output$varimp_data %>%
        slice_max(Importance, n = top_k, with_ties = FALSE) %>%
        pull(Variable)
    })
    names(top_vars) <- sapply(models_pv, function(mdl) mdl$sampletype)
    
    shared <- Reduce(intersect, top_vars)
    
    # Gene-level top k (method-agnostic)
    top_genes <- lapply(top_vars, function(vars) {
      prot_to_gene %>% filter(protein %in% vars) %>% pull(gene) %>% unique()
    })
    shared_genes <- Reduce(intersect, top_genes)
    
    list_out <- list(per_model = top_vars, overlap = shared, n_overlap = length(shared),
                     per_model_genes = top_genes, overlap_genes = shared_genes,
                     n_overlap_genes = length(shared_genes), top_k = top_k)
    
    return(list_out)
  }, simplify = FALSE, USE.NAMES = TRUE)
  
  return(varimp_overlap)
}

# Make grid of plots with auc, accuracy, varimp for sex prediction
plot_ml_plots <- function(var, model_list, pred_list, auc_list, acc_list, metadata, conc_table) {
  # Get the models to use (the ones predicting sex)
  models <- model_list[sapply(model_list, function(x) x$var == var)]
  # Order so that plasma comes first
  models <- models[match(c("Plasma", "DBS"), sapply(models, function(x) x$sampletype))]
  preds <- pred_list[names(models)]
  aucs <- auc_list[names(models)]
  accs <- acc_list[names(models)]
  
  # AUC
  auc_plts <- mapply(function(model, pred, auc) {
    get_roc_curve_data(pred$pred, !!var) %>%
      mutate(sampletype = unique(model$sampletype)) %>%
      plot() +
      annotate("text", x = .75, y = .25, label = paste0("AUC:\n", signif(auc$auc$.estimate, 2)),
               size = 4) +
      #   labs(caption = paste0("Same sample type AUC: ",
      #                         model$model$metrics %>%
      #                           filter(.metric == "roc_auc") %>%
      #                           pull(.estimate) %>%
      #                           signif(2))) +
      # Add facets as headers for the grid
      facet_wrap(~ sampletype)
    
  }, models, preds, aucs, SIMPLIFY = FALSE)
  
  # Accuracy
  acc_plts <- plot_pred_prob(preds, accs, add_num = TRUE, add_acc = TRUE, cex = 2)
  
  # Varimp
  vi_plts <- lapply(models, function(model) {
    if (inherits(model$model, "tidy_ml_nested")) {
      plt_dat <- model$model$fit$varimp_data
    } else {
      plt_dat <- model$model$varimp_data
    }
    
    # Add number of platforms an assay is included in
    n_plat <- metadata$prot_info %>% filter(protein %in% plt_dat$Variable) %>%
      summarise(n_platforms = length(unique(method)), .by = gene) %>%
      left_join(metadata$prot_info %>% select(protein, gene), by = "gene") %>%
      select(-gene)
    
    plt_dat %>%
      # Get top 25 (if there are that many)
      slice_max(Importance, n = 20) %>%
      left_join(n_plat, by = c("Variable" = "protein")) %>%
      # Shorten PRM names (otherwise they make the names super long)
      # Use the same as in the concentration table
      left_join(conc_table %>%
                  mutate(Gene_extended = paste0(Gene_extended, "_", method),
                         Gene_extended_short = paste0(Gene_extended_short, "_", method)) %>%
                  select(Gene_extended, Gene_extended_short),
                by = c("Variable" = "Gene_extended")) %>%
      mutate(Variable = case_when(is.na(Gene_extended_short) ~ Variable,
                                  TRUE ~ Gene_extended_short)) %>%
      mutate(Variable = case_when(n_platforms > 1 ~ paste0(Variable, " (", n_platforms, ")"),
                                  TRUE ~ Variable)) %>%
      ggplot(aes(xend = 0, x = Importance,
                 y = reorder(Variable, Importance), yend = reorder(Variable, Importance))) +
      geom_segment(show.legend = FALSE) +
      geom_point(show.legend = FALSE) +
      scale_x_continuous(expand = expansion(c(0, .05))) +
      # scale_colour_manual(values = c("TRUE" = "black", "FALSE" = "grey")) +
      labs(x = "Importance", y = "Assay (N platforms targeting)")
  })
  
  return(
    wrap_plots(
      reduce(list(auc_plts, acc_plts, vi_plts), append),
      ncol = 2, axis_titles = "collect_y"
    ) + plot_annotation(tag_level = "a") &
      plot_theme(10, theme_classic()) +
      theme(strip.background = element_blank(),
            strip.text = element_text(size = 14),
            plot.caption = element_text(size = 10))
  )
}