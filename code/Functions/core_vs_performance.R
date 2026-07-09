library(tidyverse)
library(compositions)

source("code/Functions/core_microbiome.R")


core_mean_occurence_vs_performance <- function(ps) {
    # define core species
    core_lactation_species <- define_core_microbiome(ps, "Species") %>% pull(otu_id)

    # add 1 to all counts to allow for clr transformation
    otu_table_offset <- phyloseq::otu_table(otu_table(ps) + 1, taxa_are_rows = TRUE)
    otu_table(ps) <- otu_table_offset

    # relative abundance
    ps_relative <- phyloseq::transform_sample_counts(ps, function(x) x / sum(x))

    # do centered log ratio: 0 = mean and high abosulte numbers means far away from the mean assuming
    # high abundance or low abundance of a core species is also bad
    ps_clr <- compositions::clr(otu_table(ps_relative)) %>% data.frame()

    # Keeping core specis
    ps_clr_core <- ps_clr %>%
        rownames_to_column("otu_id") %>%
        filter(otu_id %in% core_lactation_species) %>%
        column_to_rownames("otu_id")

    # get the means of means - being low means that all otus are close to mean clr values.
    ps_sample_means <- ps_clr_core %>%
        rename_with(~ stringr::str_replace(., "X", "")) %>%
        rename_with(~ stringr::str_replace_all(., "\\.", "-")) %>%
        colMeans() %>%
        data.frame() %>%
        rename(clr_means = ".")

    # get metadata
    metadata <- data.frame(sample_data(ps_relative)) %>%
        select("no_piglets_weaned_per_year_sow_not_for_gilts", "no_piglets_weaned_per_year_sow_not_for_gilts_index") %>%
        rownames_to_column("sample_id")

    # combine mean data with metadata
    mean_metadata <- left_join(ps_sample_means %>% rownames_to_column("sample_id"), metadata, by = "sample_id") %>% filter(!is.na(no_piglets_weaned_per_year_sow_not_for_gilts))

    # sort according to mean values
    mean_meatadata_sorted <- mean_metadata %>% arrange(abs(clr_means))

    # select best and worst top 20
    top20_mean_core <- mean_meatadata_sorted %>% head(20)
    top20_outlier_core <- mean_meatadata_sorted %>% tail(20)

    # retrun as list
    return(list(top20_mean_core, top20_outlier_core))
}
