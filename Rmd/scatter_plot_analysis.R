plot_scatter <- function(data_nest, exposure_interest, exposure_labels,
                         base_size = 8, legend_size = 10) {
  library(patchwork)

  all_plots <- list()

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

      results <- TwoSampleMR::mr(temp) %>% 
        dplyr::filter(method != "MR Egger") 
      p <- TwoSampleMR::mr_scatter_plot(results, temp)[[1]] +
        ggtitle(cohort) +
        theme_minimal(base_size = base_size) +
        theme(
          legend.title = element_blank(),
          legend.text = element_text(size = legend_size),
          legend.position = "top",
          plot.background = element_rect(fill = "white", color = "white")
        )

      if (is.null(all_plots[[metab_name]])) all_plots[[metab_name]] <- list()
      all_plots[[metab_name]][[cohort]] <- p
    }
  }

  # Combine scatter plots
  final_plots <- list()
  for (metab in names(all_plots)) {
    combined <- wrap_plots(all_plots[[metab]], nrow = 1) +
      plot_annotation(title = metab,
                      theme = theme(plot.title = element_text(size = 16, face = "bold", hjust = 0.5)))
    final_plots[[metab]] <- wrap_elements(full = combined) +
      theme(plot.margin = margin(t = 10, b = 30, unit = "pt"))
  }

  final <- wrap_plots(final_plots, ncol = 1)
  ggsave(final,
         file = here::here("output", "figures", "combined_scatter.pdf"),
         width = 7 * max(sapply(all_plots, length)),
         height = 10 * length(final_plots))
}
