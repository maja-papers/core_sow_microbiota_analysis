library(tidyverse)
library(treemap)

source("code/Functions/physeq_utils.R")

tree_map <- function(ps, rank, col_vec, tax_list, title, filename) {
    # rename species outside core species to 'Other' at taxonomic level determined by 'rank'
    new_tax <- data.frame(tax_table(ps)) %>%
        rownames_to_column("otu_id") %>%
        mutate(new_rank = if_else(otu_id %in% tax_list$otu_id, .data[[rank]], "Other")) %>%
        column_to_rownames("otu_id")

    # add the new tax_table to phyloseq object
    tax_table(ps) <- as.matrix(new_tax)

    # get abundances and add the tax names (new names)
    abundance <- get_abundance(ps)
    abundance_tax <- otu_id2tax_names_col(abundance, "otu_id", ps, "new_rank")

    # calculate combined relative abundance based on 'rank' level
    rank_list <- abundance_tax %>%
        filter(tax_names != "Other") %>%
        group_by(tax_names) %>%
        summarise(
            total = sum(abundance_perc, na.rm = TRUE),
            .groups = "drop"
        )


    # Order data
    ordered <- rank_list %>%
        arrange(desc(total)) %>%
        mutate(
            tax_label = paste0(tax_names, "\n", total)
        ) %>%
        mutate(tax_label = factor(tax_label, tax_label))

    # open file for saving
    png(filename, width = 2000, height = 2000, res = 300)

    # generate treemap plot
    tree_map_plot <- treemap(
        ordered,
        index = "tax_label",
        vSize = "total",
        type = "index",
        title = title,
        palette = col_vec,
        border.col = c("black"),
        border.lwds = 1,
        fontsize.labels = 10,
        fontcolor.labels = "#8e8e8eb3",
        fontface.labels = 3,
        align.labels = c("left", "top"),
        overlap.labels = 0.99,
        inflate.labels = FALSE
    )
    dev.off()
}
