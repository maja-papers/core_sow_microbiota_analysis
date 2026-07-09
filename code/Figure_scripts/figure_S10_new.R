source("code/Functions/core_vs_performance.R")
source("code/Functions/plot_utils.R")
source("code/Functions/box_plot_utils.R")

# get phyloseq object
load("data/physeq_objects_filt0.1.RData")

# get lactation core mean abundances
lactation_core_means <- core_mean_occurence_vs_performance(ps_lactation)
lactation_mean_core <- lactation_core_means[1]
lactation_outlier_core <- lactation_core_means[2]

# get gestation core mean abundances
gestation_core_means <- core_mean_occurence_vs_performance(ps_gestation)
gestation_mean_core <- gestation_core_means[1]
gestation_outlier_core <- gestation_core_means[2]

# combine gestation and lactation with mean abundances
good_samples <- bind_rows(gestation_mean_core, lactation_mean_core) %>%
    mutate(core_type = "Conforming")

# combine gestation and lactation with outlier abundances
bad_samples <- bind_rows(gestation_outlier_core, lactation_outlier_core) %>%
    mutate(core_type = "Divergent")

# combine alle samples
all_samples <- bind_rows(good_samples, bad_samples)

# boxplot of all samples
core_profile_comparison <- box_plotting_compare(
    metadata = all_samples,
    x = "core_type",
    y = "no_piglets_weaned_per_year_sow_not_for_gilts",
    fill = "no_piglets_weaned_per_year_sow_not_for_gilts_index",
    x_label = "Core profile",
    y_label = "No. piglets weaned (sow/year)",
    legend_pos = "right",
    compare_list = list(c("Conforming", "Divergent")),
    color_vector = c("prod_col_3"),
    legend_title = "No. piglets weaned (sow/year)"
)

# save plot
ggsave(
    file = "Figures/figure_S10.png",
    plot = core_profile_comparison,
    height = 400,
    width = 350,
    units = "mm"
)
