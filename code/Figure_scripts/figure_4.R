library(patchwork)
library(vegan)
library(otuSummary)
source("code/Functions/box_plot_utils.R")
source("code/Functions/physeq_utils.R")
source("code/Functions/plot_utils.R")
source("code/Functions/differential_abundance.R")

# get phyloseq object
load("data/physeq_objects_filt0.1.RData")

# Plot A)
# get sample data and otu counts from phyloseq obj
metadata <- data.frame(sample_data(ps))
otu_counts <- data.frame(otu_table(ps))

# set seed and rarefy to the size of smallest sample
set.seed(238)
min_sample_size <- min(colSums(otu_counts))
otu_counts_rarefied <- vegan::rrarefy(t(otu_counts), sample = min_sample_size)

# calculate alpha diversity measures
alpha_all <- otuSummary::alphaDiversity(otu_counts_rarefied, siteInCol = FALSE)

# add observed and shannon diversity measures to the metadata
metadata$alpha_observed <- alpha_all$allBio$observed
metadata$alpha_shannon <- alpha_all$allBio$shannon

# plot shannon data
shannon_plt <- box_plotting_empty_fill(
    metadata = metadata,
    x = "sampling_stage",
    y = "alpha_shannon",
    x_label = "",
    y_label = "Shannon's diversity index",
    color_vector = "c(stage_col)"
)

# plot observed
observed_plt <- box_plotting_empty_fill(
    metadata = metadata,
    x = "sampling_stage",
    y = "alpha_observed",
    x_label = "",
    y_label = "Observed OTUs",
    color_vector = "c(stage_col)"
)

# Plot B)
# aglommerate in species level
ps_species <- phyloseq::tax_glom(ps, "Species")

# run differential analysis on sampling stage taking Country into account
sampling_country <- ancom_2groups(
    physeq_obj = ps_species,
    formula = "Country + sampling_stage",
    group = "sampling_stage",
    positive_direction = "DA in lactation",
    negative_direction = "DA in gestation",
    rank = "Species"
)

# plot relative abunance of DA species
DA_rabu_sampling_stage <- rabu_with_DA(
    DA_res = sampling_country,
    lfc_col = "lfc_sampling_stageL21",
    predictor = "sampling_stage",
    val1 = "L21",
    val = "G109",
    filt_threshold = 0.005,
    colors = stage_col,
    physeq_obj = ps_species,
    legend_title = "Sampling stage"
)


# combine plots
shannon_plt <- shannon_plt + labs(tag = "A") + theme(plot.tag = element_text(size = 32, face = "plain"))
observed_plt <- observed_plt

DA_rabu_sampling_stage <- DA_rabu_sampling_stage + labs(tag = "B")

alpha_part <- shannon_plt | observed_plt
combined_plots <- ((shannon_plt | observed_plt) | DA_rabu_sampling_stage) + plot_layout(widths = c(0.15, 0.15, 0.65))

# save plot
ggsave(
    file = "Figures/figure4.png",
    plot = combined_plots,
    height = 400,
    width = 750,
    units = "mm"
)
