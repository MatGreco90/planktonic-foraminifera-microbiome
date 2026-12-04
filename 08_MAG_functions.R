# CAZy capacity of the MAGs for seven particle-associated polysaccharide classes,
# per MAG and by host habitat.
#
# Input:  Supplementary Tables S2 (MAG quality and taxonomy) and S4 (CAZy families
#         per MAG, from DRAM), ps_forams.rds
# Output: mags.rds, cazy_classes.rds
#
# MAGs: MetaBAT2 bins with >= 50% completeness and < 10% contamination (CheckM),
# prokaryotic; see Methods. KEGG module completeness per MAG is in Table S3.

library(tidyverse)
library(phyloseq)
library(readxl)


# MAG list with CheckM completeness and contamination (Table S2)

mag2taxa <- read_excel('Supplementary_Tables.xlsx', sheet = 'Table S2') %>%
  transmute(
    bin_id = MAG,
    completeness = `Completeness (%)`,
    contamination = `Contamination (%)`
  ) %>%
  arrange(bin_id)
saveRDS(mag2taxa, 'mags.rds')

# CAZy families assigned to each substrate class

cazy_targets <- tribble(
  ~substrate_class,                    ~family,
  'Chitin',                            'GH18',
  'Chitin',                            'GH19',
  'Chitin',                            'GH20',
  'Laminarin (algal storage glucan)',  'GH16',
  'Laminarin (algal storage glucan)',  'GH17',
  'Laminarin (algal storage glucan)',  'GH30',
  'Laminarin (algal storage glucan)',  'GH55',
  'Laminarin (algal storage glucan)',  'GH64',
  'Laminarin (algal storage glucan)',  'GH81',
  'Alginate',                          'PL6',
  'Alginate',                          'PL7',
  'Alginate',                          'PL14',
  'Alginate',                          'PL15',
  'Alginate',                          'PL17',
  'Alginate',                          'PL18',
  'Alginate',                          'PL36',
  'Agar',                              'GH16',
  'Agar',                              'GH50',
  'Agar',                              'GH86',
  'Agar',                              'GH118',
  'Cellulose / hemicellulose',         'GH5',
  'Cellulose / hemicellulose',         'GH6',
  'Cellulose / hemicellulose',         'GH8',
  'Cellulose / hemicellulose',         'GH9',
  'Cellulose / hemicellulose',         'GH10',
  'Cellulose / hemicellulose',         'GH11',
  'Cellulose / hemicellulose',         'GH26',
  'Cellulose / hemicellulose',         'GH44',
  'Cellulose / hemicellulose',         'GH48',
  'Cellulose / hemicellulose',         'GH53',
  'Pectin',                            'GH28',
  'Pectin',                            'PL1',
  'Pectin',                            'PL9',
  'Pectin',                            'PL10',
  'Fucoidan',                          'GH29',
  'Fucoidan',                          'GH95',
  'Fucoidan',                          'GH141'
)

# Genes per MAG and substrate class, from the per-family counts in Table S4

cazy_families <- read_excel('Supplementary_Tables.xlsx', sheet = 'Table S4')

bin_class_counts <- cazy_families |>
  select(bin_id, family, n_genes) |>
  inner_join(cazy_targets, by = 'family', relationship = 'many-to-many') |>
  group_by(bin_id, substrate_class) |>
  summarise(n_genes = as.integer(sum(n_genes)), .groups = 'drop')

prok_mag <- mag2taxa$bin_id

bin_class_matrix <- tibble(bin_id = prok_mag) |>
  crossing(substrate_class = unique(cazy_targets$substrate_class)) |>
  left_join(bin_class_counts, by = c('bin_id', 'substrate_class')) |>
  mutate(n_genes = replace_na(n_genes, 0L), present = n_genes > 0)

overall_inventory <- bin_class_matrix |>
  group_by(substrate_class) |>
  summarise(
    n_bins_with_hit = sum(present),
    n_bins_total = n(),
    pct_bins = 100 * n_bins_with_hit / n_bins_total,
    total_genes = sum(n_genes),
    .groups = 'drop'
  ) |>
  arrange(desc(pct_bins))

# Share of MAGs (and of pools) with each substrate class, by host habitat

physeq_foram_fig5 <- readRDS('ps_forams.rds')
meta_df_fig5 <- data.frame(phyloseq::sample_data(physeq_foram_fig5)) |>
  rownames_to_column('pool_id')

bin2pool <- mag2taxa |>
  transmute(bin_id, pool_id = tolower(sub('_bin.*', '', bin_id)))

bin_habitat_matrix <- bin_class_matrix |>
  left_join(bin2pool, by = 'bin_id') |>
  left_join(
    meta_df_fig5 |> select(pool_id, habitat, clade, symbiosis, species),
    by = 'pool_id'
  ) |>
  mutate(
    habitat = case_when(
      grepl('SUR', habitat) ~ 'Surface-dwellers',
      grepl('DEEP', habitat) ~ 'Deep-dwellers',
      TRUE ~ habitat
    )
  )

habitat_by_class_bin <- bin_habitat_matrix |>
  filter(!is.na(habitat)) |>
  group_by(habitat, substrate_class) |>
  summarise(
    n_bins_with_hit = sum(present),
    n_bins_total = n(),
    pct_bins = 100 * n_bins_with_hit / n_bins_total,
    .groups = 'drop'
  )

pool_class_presence <- bin_habitat_matrix |>
  filter(!is.na(habitat)) |>
  group_by(pool_id, habitat, substrate_class) |>
  summarise(present = any(present), .groups = 'drop')

habitat_by_class_pool <- pool_class_presence |>
  group_by(habitat, substrate_class) |>
  summarise(
    n_pools_with_hit = sum(present),
    n_pools_total = n(),
    pct_pools = 100 * n_pools_with_hit / n_pools_total,
    .groups = 'drop'
  )

saveRDS(
  list(
    overall_inventory = overall_inventory,
    bin_habitat_matrix = bin_habitat_matrix,
    habitat_by_class_bin = habitat_by_class_bin,
    habitat_by_class_pool = habitat_by_class_pool
  ),
  'cazy_classes.rds'
)
