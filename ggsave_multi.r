ggsave_multi <- function(...,
                         file_path = NULL,
                         n_per_page = NULL,
                         n_pages = NULL,
                         return_plots = FALSE,
                         return_blanks = FALSE,
                         height = 7,
                         width = 7,
                         nrow = NULL,
                         ncol = NULL,
                         guides = NULL) {
  # Function for saving multiple ggplot plots (possibly) on multiple pages into a pdf file.
  # If no file path is provided the function only generates a nested list where the provided plots
  # have been distributed into
  # ..., either a list of ggplots or ggplots separately, to be plotted multiple together
  # file_path, character of length 1 that, if provided, will be used as the file name of the output file (PDF file with multiple plots per page)
  # n_per_page, numeric indicating the number of plots to include on each page
  # n_pages, numeric indicating how many pages the plots should be distributed on
  # May give fewer pages than specified if the specified number of pages would result in more than one page getting fewer plots than the previous pages
  # n_per_page and n_pages are mutually exclusive, provide one of them
  # return_plots, logical, if TRUE the function returns the plots in a nested list, each element containing the plots plotted on each page
  # return_blanks, logical, if TRUE the output will contain plot_spacer() elements in pages with fewer real plots, to fill up the space on the page
  # height, width, numerics of length 1 to be used as input to the pdf function
  # nrow, ncol, numerics given to the wrap_plots function, specifying the number of rows and columns, respectively, to have on each page
  # guides, character given to the wrap_plots function, specifying how legends should be treated
  
  if (all(sapply(list(...), is.ggplot))) {
    # Plots not given as a list, put in a list
    plts <- list(...)
    
  } else if (length(list(...)) > 1) {
    # More than one unnamed argument but not all are ggplots?! no output!
    stop("As unnamed arguments, provide ggplot objects or one list containing ggplot objects")
    
  } else if (is.list(..1)) {
    # Plots are in a list (first argument of ... only)
    plts <- ..1
    
  } else {
    # No plots, no list, no output!
    stop("As unnamed arguments, provide ggplot objects or one list containing ggplot objects")
    
  }
  
  # If both n_per_page and n_pages are specified, complain
  # Also complain if neither is specified
  if ((!is.null(n_per_page) & !is.null(n_pages)) |
      (is.null(n_per_page) & is.null(n_pages))) {
    stop("Specify either n_per_page or n_pages")
  }
  
  # Split list of plots into list with multiple plots per element
  if (!is.null(n_per_page)) {
    splits <- split(seq_along(plts),
                    ceiling(seq_along(plts) / n_per_page))
    
  } else if (!is.null(n_pages)) {
    splits <- split(seq_along(plts),
                    ceiling(seq_along(plts) / ceiling(length(plts) / n_pages)))
  }
  
  plts_to_plot <- lapply(splits, \(x) {
    # Count to see if the page has fewer plots
    if (length(x) < max(length(splits))) {
      # If so, fill up with plot spacers
      return(c(plts[x], rep(list(plot_spacer()), max(lengths(splits)) - length(x))))
      
    } else {
      return(plts[x])
      
    }
  })
  
  # Save plots as a pdf file if a path has been provided
  if (!is.null(file_path)) {
    pdf(file_path, onefile = T, height = height, width = width)
    for (i in plts_to_plot) {
      print(
        wrap_plots(i, guides = guides, nrow = nrow, ncol = ncol)
      )
    }
    dev.off()
  }
  
  # Return the plot list if desired
  if (return_plots) {
    if (return_blanks) {return(plts_to_plot)}
    else {return(lapply(splits, \(x) {plts[x]}))}
  } else (return(NULL))
}