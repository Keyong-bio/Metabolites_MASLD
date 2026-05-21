perform_single_snp_analysis <- function(data_nest, exposure_interest, exposure_labels, include_methods = c("mr_ivw", 
                                                                                                           "mr_egger_regression")) {
  library(patchwork)

  all_forest <- list()
  all_funnel <- list()

  for (i in seq_along(data_nest)) {
    for (j in seq_along(data_nest[[i]])) {
      temp <- data_nest[[i]][[j]] %>%
        dplyr::mutate(outcome = case_match(outcome,
          "deCODE" ~ "deCODE_MASLD",
          "interM" ~ "Intermountain_MASLD",
          "NAFLD_MVP_cohort" ~ "MVP_MASLD",
          "NAFLD_Biopsy" ~ "Biopsy_MASLD",
          "EHR_MASLD" ~ "EHR_MASLD"
        ))

      metab_name <- temp$exposure[[1]]

      if (metab_name %in% names(exposure_labels)) {
        metab_name <- exposure_labels[[metab_name]]
      }

      cohort <- temp$outcome[[1]]

      if (!metab_name %in% exposure_interest) next

      res_single <- TwoSampleMR::mr_singlesnp(temp, all_method = include_methods)

      p_forest <- TwoSampleMR::mr_forest_plot(res_single)[[1]] +
        ggtitle(cohort) +
        theme(
          axis.title.x = element_text(size = 12),
          axis.title.y = element_text(size = 12),
          axis.text.x = element_text(size = 10),
          axis.text.y = element_text(size = 10)
        )

      p_funnel <- TwoSampleMR::mr_funnel_plot(res_single)[[1]] +
        ggtitle(cohort) +
        theme(
          axis.title.x = element_text(size = 12),
          axis.title.y = element_text(size = 12),
          axis.text.x = element_text(size = 10),
          axis.text.y = element_text(size = 10)
        )

      if (is.null(all_forest[[metab_name]])) all_forest[[metab_name]] <- list()
      if (is.null(all_funnel[[metab_name]])) all_funnel[[metab_name]] <- list()

      all_forest[[metab_name]][[cohort]] <- p_forest
      all_funnel[[metab_name]][[cohort]] <- p_funnel
    }
  }

  # Combine forest plots
  final_forest <- list()
  for (metab in names(all_forest)) {
    combined <- wrap_plots(all_forest[[metab]], nrow = 1) +
      plot_annotation(title = metab,
                      theme = theme(plot.title = element_text(size = 16, face = "bold", hjust = 0.5)))
    final_forest[[metab]] <- wrap_elements(full = combined) +
      theme(plot.margin = margin(t = 10, b = 30, unit = "pt"))
  }

  final_f <- wrap_plots(final_forest, ncol = 1)

  # ggsave(final_f,
  #        file = here::here("output", "figures", "combined_forest.pdf"),
  #        width = 7 * max(sapply(all_forest, length)),
  #        height = 10 * length(final_forest))

  # Combine funnel plots
  final_funnel <- list()
  for (metab in names(all_funnel)) {
    combined <- wrap_plots(all_funnel[[metab]], nrow = 1) +
      plot_annotation(title = metab,
                      theme = theme(plot.title = element_text(size = 16, face = "bold", hjust = 0.5)))
    final_funnel[[metab]] <- wrap_elements(full = combined) +
      theme(plot.margin = margin(t = 10, b = 30, unit = "pt"))
  }

  final_fn <- wrap_plots(final_funnel, ncol = 1)
  # ggsave(final_fn,
  #        file = here::here("output", "figures", "combined_funnel.pdf"),
  #        width = 7 * max(sapply(all_funnel, length)),
  #        height = 10 * length(final_funnel))
  return(list(forest = final_f, funnel = final_fn))
}
