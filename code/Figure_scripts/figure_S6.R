library(patchwork)
source("code/Functions/PCoA_plot.R")
source("code/Functions/dist_utils.R")

# get phyloseq obj
load("data/physeq_objects_filt0.1.RData")

# get distance matric with robust aitchison
robust_ait_full <- robust_ait(ps)

# create pcoa plot for country
corn_pcoa <- PCoA_plot_generation(
    physeq_obj = ps,
    dist = robust_ait_full,
    fill_var = "feed_corn",
    shape_vector = c(21, 23),
    color_vector = probiotic_col,
    label_vector = c("corn" = "corn, n = 187", "0" = "No corn, n = 202"),
    plt_title = "",
    legend_title = "Corn in feed",
    legend_pos = c(0.89, 0.07)
)

# add tag and title
corn_pcoa <- corn_pcoa + labs(tag = "A) Corn in Feed") + theme(plot.tag.position = c(0.55, 0.98))

# create pcoa plot for sampling stage
soy_pcoa <- PCoA_plot_generation(
    physeq_obj = ps,
    dist = robust_ait_full,
    fill_var = "feed_soy",
    shape_vector = c(21, 23),
    color_vector = probiotic_col,
    label_vector = c("soy" = "soy, n = 224", "0" = "No soy, n = 165"),
    plt_title = "",
    legend_title = "Soy in feed",
    legend_pos = c(0.89, 0.07)
)
# add tag and title
soy_pcoa <- soy_pcoa + labs(tag = "B) Soy in Feed") + theme(plot.tag.position = c(0.55, 0.98))

# combine into one plot
combined <- (corn_pcoa + soy_pcoa)

# save plot
ggsave(
    filename = "Figures/Figure_S6.png",
    plot(combined),
    height = 300,
    width = 550,
    units = "mm"
)
