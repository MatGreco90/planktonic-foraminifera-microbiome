# Prevalence of prokaryotic OTUs in foraminifera vs. the ambient ocean (Tara Oceans),
# Fisher's exact test per OTU; exclusivity checked at genus and family level.
#
# Input:  ps_forams_tara_prok.rds
# Output: prevalence_host_vs_ocean.rds, prevalence_exclusivity.rds,
#         Table_S17.csv

library(tidyverse)
library(phyloseq)


# Presence/absence prevalence in foraminifera and ocean samples; Fisher test, BH-adjusted

physeq_full <- readRDS('ps_forams_tara_prok.rds')

full_otu_mat <- as(otu_table(physeq_full), 'matrix')
if (!taxa_are_rows(physeq_full)) {
  full_otu_mat <- t(full_otu_mat)
}

full_metadata <- as(sample_data(physeq_full), 'data.frame') %>%
  mutate(
    sample_origin = if_else(
      grepl('Foram', sample_type),
      'Foraminifera',
      'Ocean'
    )
  )

host_samples <- full_metadata$sample_origin == 'Foraminifera'
ocean_samples <- full_metadata$sample_origin == 'Ocean'

presence_absence <- (full_otu_mat > 0) * 1
prev_host <- rowMeans(presence_absence[, host_samples])
prev_ocean <- rowMeans(presence_absence[, ocean_samples])
all_otus <- rownames(full_otu_mat)

prev_df <- data.frame(
  OTU = all_otus,
  prev_host = prev_host[all_otus],
  prev_ocean = prev_ocean[all_otus]
)

pvals <- sapply(all_otus, function(otu) {
  tab <- table(presence_absence[otu, ], full_metadata$sample_origin)
  fisher.test(tab)$p.value
})

prev_df$pvalue <- pvals
prev_df$padj <- p.adjust(pvals, method = 'BH')
prev_df$diff <- prev_df$prev_host - prev_df$prev_ocean
prev_df <- prev_df %>% mutate(log10_padj = -log10(padj))

saveRDS(prev_df, 'prevalence_host_vs_ocean.rds')

# Is a foraminifera-exclusive OTU also exclusive at genus / family level?

prev_df_base <- readRDS('prevalence_host_vs_ocean.rds')
full_prok_subset_excl <- readRDS('ps_forams_tara_prok.rds')

tax_df_excl <- as.data.frame(tax_table(full_prok_subset_excl)) %>%
  rownames_to_column('OTU') %>%
  select(OTU, phylum, class, order, family, genus)

unresolved_pattern <- 'unknown|uncultured|IncertaeSedis|unclassified|metagenome'

tax_df_excl <- tax_df_excl %>%
  mutate(
    genus_resolved = !is.na(genus) &
      genus != '' &
      !grepl(unresolved_pattern, genus, ignore.case = TRUE),
    family_resolved = !is.na(family) &
      family != '' &
      !grepl(unresolved_pattern, family, ignore.case = TRUE)
  )

prev_tax_excl <- prev_df_base %>% left_join(tax_df_excl, by = 'OTU')

genus_ocean_presence <- prev_tax_excl %>%
  filter(genus_resolved) %>%
  group_by(genus) %>%
  summarise(
    n_otus_genus = n(),
    n_otus_genus_in_ocean = sum(prev_ocean > 0),
    genus_exclusive_to_forams = n_otus_genus_in_ocean == 0,
    .groups = 'drop'
  )

family_ocean_presence <- prev_tax_excl %>%
  filter(family_resolved) %>%
  group_by(family) %>%
  summarise(
    n_otus_family = n(),
    n_otus_family_in_ocean = sum(prev_ocean > 0),
    family_exclusive_to_forams = n_otus_family_in_ocean == 0,
    .groups = 'drop'
  )

prev_df_with_exclusivity <- prev_tax_excl %>%
  left_join(genus_ocean_presence, by = 'genus') %>%
  left_join(family_ocean_presence, by = 'family') %>%
  mutate(
    genus_exclusive_to_forams = if_else(
      genus_resolved,
      genus_exclusive_to_forams,
      NA
    ),
    family_exclusive_to_forams = if_else(
      family_resolved,
      family_exclusive_to_forams,
      NA
    )
  )

n_foram_excl <- prev_df_with_exclusivity %>%
  filter(padj < 0.05, diff > 0, prev_ocean == 0) %>%
  nrow()
n_genus_excl <- prev_df_with_exclusivity %>%
  filter(padj < 0.05, diff > 0, prev_ocean == 0, genus_exclusive_to_forams) %>%
  nrow()

saveRDS(
  prev_df_with_exclusivity,
  'prevalence_exclusivity.rds'
)

# Table S17: host vs. ocean prevalence of all prokaryotic OTUs

prevalence_table <- readRDS(
  'prevalence_exclusivity.rds'
)

write.csv(prevalence_table, 'Table_S17.csv', row.names = FALSE)
