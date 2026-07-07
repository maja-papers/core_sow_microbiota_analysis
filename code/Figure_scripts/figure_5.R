library(tidyverse)
library(phyloseq)
library(patchwork)

source("code/Functions/physeq_utils.R")
source("code/Functions/plot_utils.R")
source("code/Functions/differential_abundance.R")
source("code/Functions/PCoA_plot.R")
source("code/Functions/dist_utils.R")
source("code/Functions/box_plot_utils.R")


# get phyloseq objetct
load("data/physeq_objects_filt0.1.RData")

# agglommerate to species
ps_species <- phyloseq::tax_glom(ps, "Species")

# split phyloseq to gestation and lactation
physeq_divided <- split_physeq_in_two(ps_species, feature = "sampling_stage", value1 = "L21", value2 = "G109")
physeq_lac <- physeq_divided[[1]]
physeq_ges <- physeq_divided[[2]]

# fig A & B
# differentially abundance analysis on performance in lactation
productivity3_lac <- ancom_2groups(
    physeq_obj = physeq_lac,
    formula = "no_piglets_weaned_per_year_sow_not_for_gilts_index2",
    group = "no_piglets_weaned_per_year_sow_not_for_gilts_index2",
    positive_direction = "DA in high",
    negative_direction = "DA in low",
    rank = "Species"
)

# differentially abundance analysis on performance in gestation
productivity3_ges <- ancom_2groups(
    physeq_obj = physeq_ges,
    formula = "no_piglets_weaned_per_year_sow_not_for_gilts_index2",
    group = "no_piglets_weaned_per_year_sow_not_for_gilts_index2",
    positive_direction = "DA in high",
    negative_direction = "DA in low",
    rank = "Species"
)

# relative abundance plot of DA species in lactation
da_lac <- rabu_with_DA(productivity3_lac,
    lfc_col = "lfc_no_piglets_weaned_per_year_sow_not_for_gilts_index2Good>37.1",
    predictor = "no_piglets_weaned_per_year_sow_not_for_gilts_index2",
    val1 = "Good>37.1",
    val2 = "Bad<37.1",
    filt_threshold = 0.0005,
    colors = prod_col_2,
    physeq_obj = physeq_lac,
    legend_title = "No weaned piglets/sow/year",
    legend_names = c("High >37.1", "Low <37.1")
)

# relative abundance plot of DA species in gestation
da_ges <- rabu_with_DA(productivity3_ges,
    lfc_col = "lfc_no_piglets_weaned_per_year_sow_not_for_gilts_index2Good>37.1",
    predictor = "no_piglets_weaned_per_year_sow_not_for_gilts_index2",
    val1 = "Good>37.1",
    val2 = "Bad<37.1",
    filt_threshold = 0.0005,
    colors = prod_col_2,
    physeq_obj = physeq_ges,
    legend_title = "No weaned piglets/sow/year",
    legend_names = c("High >37.1", "Low <37.1")
)

# Fig C
# get robust aitchison distance matrix
robust_ait_full <- robust_ait(ps)

# plot pcoa of perfomance of the 4 groups of bad and good performers in gestation and lactation
stage_performance_pcoa <- PCoA_plot_generation(
    physeq_obj = ps,
    dist = robust_ait_full,
    fill_var = "enterotypes4",
    shape_vector = c(22, 23, 24, 25),
    color_vector = stage_performance_col,
    label_vector = c(
        "Gestation_good" = "Gestation High, n=18", "Gestation_bad" = "Gestation Low, n=97",
        "Lactation_bad" = "Lactation Low, n=94", "Lactation_good" = "Lactation High, n=17"
    ),
    plt_title = "",
    legend_title = "Performance groups",
    legend_pos = c(0.87, 0.11)
) + coord_cartesian()


# fig D
# differentially abundant species across performance - extracted from productivity3_lac
da_otus <- c("OTU803", "OTU2526", "OTU763", "OTU533", "OTU1421", "OTU950")

# relative abundance
ps_species_ra <- phyloseq::transform_sample_counts(ps_species, function(x) x / sum(x))


# filter DA otus and add taxnames
count_data <- data.frame(otu_table(ps_species_ra)) %>%
    rownames_to_column("otu_id") %>%
    filter(otu_id %in% da_otus) %>%
    otu_id2tax_names_col(., "otu_id", ps_species_ra, "Species")

# fix sample names to match with metadata sample names and transpose
count_data_transposed <- count_data %>%
    rename_with(~ stringr::str_replace(., "X", "")) %>%
    rename_with(~ stringr::str_replace_all(., "\\.", "-")) %>%
    t(.) %>%
    as.data.frame() %>%
    rownames_to_column("name")

# get metadata column
metadata <- data.frame(sample_data(ps_species_ra)) %>%
    select(sampling_stage) %>%
    rownames_to_column("name")

# combine metadata with additional rows needed to match count data
metadata_full <- bind_rows(
    tibble(name = "otu_id", sampling_stage = NA),
    metadata,
    tibble(name = "tax_names", sampling_stage = "sampling_stage")
)

# combine metadata and relative abundance data
plot_data <- cbind(count_data_transposed, metadata_full$sampling_stage)

# fix column names
colnames(plot_data) <- as.character(plot_data[nrow(plot_data), ])
plot_data <- plot_data[-nrow(plot_data), ] %>%
    column_to_rownames("tax_names") %>%
    rename_with(~ stringr::str_replace(., "_Gram-positive", "")) %>%
    rename_with(~ stringr::str_replace(., "_bacterium", ""))

# make counts numeric
plot_data_numeric <- plot_data[-1, ] %>% mutate(across(-last_col(), as.numeric))

# change dataformat to a long version
plot_data_long <- plot_data_numeric %>%
    rownames_to_column("sample_id") %>%
    pivot_longer(
        cols = -c(sample_id, sampling_stage),
        names_to = "species",
        values_to = "abundance"
    ) %>%
    mutate(species = gsub("_", " ", species))

# make violin plots
violin_plots <- violin_plotting_compare(metadata = plot_data_long, x = "sampling_stage", y = "abundance", fill = "sampling_stage", x_label = "Sampling stage", y_label = "Relative abundance", legend_pos = "", compare_list = list(
    c("G109", "L21")
), color_vector = c("stage_col"), legend_title = "Timepoint", facet = "species", facet_row = 3)

violin_plots <- violin_plots +
    theme(
        strip.text.x = element_text(
            size = 18,
            face = "italic",
            margin = margin(t = 50, b = 0)
        ),
        strip.background = element_blank()
    ) +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.05)))


# add tags and adjust sizes for  plots
da_ges <- da_ges + labs(tag = "A") + theme(aspect.ratio = 0.5)
da_lac <- da_lac + labs(tag = "B") + theme(aspect.ratio = 0.5)
stage_performance_pcoa <- stage_performance_pcoa + labs(tag = "C") + theme(plot.tag = element_text(size = 32, face = "plain"))
violin_plots <- violin_plots + labs(tag = "D") + theme(plot.tag = element_text(size = 32, face = "plain"))

# combine into one plot
left_up <- da_ges / da_lac + plot_layout(guides = "collect")
left_col <- (left_up / wrap_elements(full = stage_performance_pcoa)) + plot_layout(heights = c(1, 1, 3))
combined <- left_col | plot_spacer() | violin_plots

combined <- combined + plot_layout(widths = c(1, 0.01, 1))

# save plot
ggsave(
    file = "Figures/figure5.png",
    plot = combined,
    height = 800,
    width = 700,
    units = "mm"
)
