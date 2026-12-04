# Occupancy (share of pools in which each OTU occurs), occupancy classes, and
# core microbiome membership (>= 70% of pools).
#
# Input:  ps_forams.rds
# Output: occupancy.rds, core_microbiome*.rds,
#         Table_S9.csv, Table_S10.csv

library(tidyverse)
library(phyloseq)
library(microbiome)


# Occupancy, mean relative abundance and occupancy class of every OTU, per domain

ps_foram <- readRDS('ps_forams.rds')
ps_euk <- subset_taxa(ps_foram, grepl('Euk', domain))
ps_prok <- subset_taxa(ps_foram, !grepl('Euk', domain))

make_occ_df <- function(ps) {
  mat <- as(otu_table(ps), 'matrix')
  if (!taxa_are_rows(ps)) {
    mat <- t(mat)
  }

  occupancy <- rowSums(mat > 0) / ncol(mat)

  tax_df <- as.data.frame(tax_table(ps)) %>%
    rownames_to_column('OTU') %>%
    select(OTU, phylum, class)

  mean_rel <- rowMeans(sweep(mat, 2, colSums(mat), '/') * 100)

  data.frame(
    OTU = names(occupancy),
    occupancy = occupancy,
    mean_rel = mean_rel
  ) %>%
    left_join(tax_df, by = 'OTU') %>%
    mutate(
      class = if_else(is.na(class) | class == '', 'Unassigned', class),
      class = case_when(
        grepl('Incertae|CladeV', class) ~ phylum,
        is.na(phylum) | phylum == '' ~ 'Unassigned',
        TRUE ~ class
      ),
      occupancy_class = factor(
        case_when(
          occupancy >= 0.50 ~ 'High (>=50%)',
          occupancy >= 0.25 ~ 'Moderate (25-50%)',
          occupancy >= 0.10 ~ 'Low (10-25%)',
          TRUE ~ 'Rare (<10%)'
        ),
        levels = c(
          'High (>=50%)',
          'Moderate (25-50%)',
          'Low (10-25%)',
          'Rare (<10%)'
        )
      )
    )
}

occ_euk <- make_occ_df(ps_euk)
occ_prok <- make_occ_df(ps_prok)

# Top classes kept for display, the rest grouped as "Other"

add_class_plot <- function(df, n_top = 15) {
  top <- df %>%
    count(class, sort = TRUE) %>%
    slice_head(n = n_top) %>%
    pull(class)
  df %>% mutate(class_plot = if_else(class %in% top, class, 'Other'))
}

occ_euk <- add_class_plot(occ_euk)
occ_prok <- add_class_plot(occ_prok)

saveRDS(list(euk = occ_euk, prok = occ_prok), 'occupancy.rds')

# Core microbiome: OTUs present in >= 70% of pools

ps_raw_sp <- readRDS('ps_forams.rds')

get_core_members <- function(ps, prevalence = 0.7) {
  ps_pa <- microbiome::transform(ps, 'pa')
  core_members(ps_pa, prevalence = prevalence)
}

core_sets <- list(
  list(level = 'OTU', scope = 'Full', ps = ps_raw_sp)
)

core_microbiome_table <- map_dfr(core_sets, function(x) {
  core_taxa <- get_core_members(x$ps)
  tibble(
    level = x$level,
    scope = x$scope,
    n_taxa_total = ntaxa(x$ps),
    n_core = length(core_taxa),
    core_taxa = list(core_taxa)
  )
})

saveRDS(core_microbiome_table, 'core_microbiome.rds')

core_microbiome_taxa_long <- map_dfr(core_sets, function(x) {
  core_taxa <- get_core_members(x$ps)
  if (length(core_taxa) == 0) {
    return(tibble())
  }
  as.data.frame(tax_table(x$ps)) %>%
    rownames_to_column('taxon_id') %>%
    filter(taxon_id %in% core_taxa) %>%
    transmute(
      level = x$level,
      scope = x$scope,
      taxon_id,
      taxon_name = if (x$level == 'Family') family else taxon_id,
      domain,
      phylum,
      class,
      order,
      family,
      genus = if (x$level == 'Family') NA_character_ else genus
    )
}) %>%
  arrange(level, scope, taxon_name)

saveRDS(
  core_microbiome_taxa_long,
  'core_microbiome_taxa.rds'
)

# Table S9: per-OTU occupancy

occupancy_lists <- readRDS('occupancy.rds')

occupancy_table <- bind_rows(
  occupancy_lists$euk %>% mutate(domain = 'Eukaryota'),
  occupancy_lists$prok %>% mutate(domain = 'Prokaryote')
) %>%
  relocate(domain, OTU) %>%
  arrange(domain, desc(occupancy))

write.csv(occupancy_table, 'Table_S9.csv', row.names = FALSE)

# Table S10: core microbiome taxa

core_taxa_table <- readRDS('core_microbiome_taxa.rds') %>%
  select(-level, -scope)

write.csv(
  core_taxa_table,
  'Table_S10.csv',
  row.names = FALSE
)
