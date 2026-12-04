# Species-matched comparison with published foraminiferal microbiome studies:
# taxa reported for N. incompta, N. pachyderma (Baffin Bay) and G. bulloides,
# looked up in the same host species here.
#
# Input:  ps_forams_tara_prok.rds
# Output: literature_comparison.rds

library(tidyverse)
library(phyloseq)


ps_full_prok_s8 <- readRDS('ps_forams_tara_prok.rds')
tax_df_s8 <- as.data.frame(tax_table(ps_full_prok_s8)) %>%
  rownames_to_column('OTU')

md_s8 <- as(sample_data(ps_full_prok_s8), 'data.frame') %>% rownames_to_column('sample')
mat_s8 <- as(otu_table(ps_full_prok_s8), 'matrix')
if (!taxa_are_rows(ps_full_prok_s8)) mat_s8 <- t(mat_s8)
relabund_s8 <- sweep(mat_s8, 2, colSums(mat_s8), '/') * 100
foram_samples_s8 <- md_s8 %>% filter(sample_type == 'Foraminifera') %>% pull(sample)

relabund_long_s8 <- as.data.frame(relabund_s8[, foram_samples_s8, drop = FALSE]) %>%
  rownames_to_column('OTU') %>%
  pivot_longer(-OTU, names_to = 'sample', values_to = 'rel_abund') %>%
  left_join(tax_df_s8 %>% select(OTU, family, order, genus), by = 'OTU') %>%
  left_join(md_s8 %>% select(sample, species), by = 'sample')

panelA_df_s8 <- relabund_long_s8 %>%
  filter(species == 'Neogloboquadrina incompta', order %in% c('Alteromonadales', 'Vibrionales')) %>%
  group_by(sample) %>% summarise(pct = sum(rel_abund), .groups = 'drop') %>%
  mutate(sample_label = c('JL-19', 'JL-20')[match(sample, sort(unique(sample)))])

npach_samples_all_s8 <- md_s8 %>% filter(species == 'Neogloboquadrina pachyderma') %>% pull(sample)
npach_samples_baffin_s8 <- intersect(npach_samples_all_s8, c('jl3_metagenome_bins', 'jl4_metagenome_bins'))
npach_core_genera_s8 <- c('Pseudoalteromonas', 'Paraglaciecola', 'Tenacibaculum', 'Bradyrhizobium')

check_occ_s8 <- function(samples) {
  out <- map_dfr(npach_core_genera_s8, function(g) {
    otus <- tax_df_s8 %>% filter(genus == g) %>% pull(OTU)
    sub <- mat_s8[rownames(mat_s8) %in% otus, samples, drop = FALSE]
    tibble(taxon = g, n_present = sum(colSums(sub) > 0), n_samples = length(samples), n_reads = sum(sub))
  })
  halieaceae_otus <- tax_df_s8 %>% filter(family == 'Halieaceae') %>% pull(OTU)
  sub <- mat_s8[rownames(mat_s8) %in% halieaceae_otus, samples, drop = FALSE]
  bind_rows(out, tibble(taxon = 'Halieaceae', n_present = sum(colSums(sub) > 0), n_samples = length(samples), n_reads = sum(sub)))
}

npach_core_occ_s8 <- check_occ_s8(npach_samples_baffin_s8) %>% mutate(pct_pools = 100 * n_present / n_samples)

panelC_df_s8 <- relabund_long_s8 %>%
  filter(species == 'Globigerina bulloides', grepl('Synechococcus|Cyanobium', genus, ignore.case = TRUE)) %>%
  group_by(sample) %>% summarise(pct = sum(rel_abund), .groups = 'drop') %>%
  mutate(sample_label = c('JL-01', 'JL-02')[match(sample, sort(unique(sample)))])

# Published values (Bird et al. 2025, N. pachyderma core taxa)

bird2025_ref_s8 <- tribble(
  ~taxon,               ~ref_pct,
  'Pseudoalteromonas',  25 / 28 * 100,
  'Paraglaciecola',     25 / 28 * 100,
  'Tenacibaculum',      24 / 28 * 100,
  'Halieaceae',         26 / 28 * 100,
  'Bradyrhizobium',     23 / 28 * 100
)

taxon_order_s8 <- rev(c('Pseudoalteromonas', 'Paraglaciecola', 'Tenacibaculum', 'Halieaceae', 'Bradyrhizobium'))
panelB_df_s8 <- npach_core_occ_s8 %>%
  left_join(bird2025_ref_s8, by = 'taxon') %>%
  mutate(taxon = factor(paste0('*', taxon, '*'), levels = paste0('*', taxon_order_s8, '*')))
bird2025_ref_s8 <- bird2025_ref_s8 %>%
  mutate(taxon = factor(paste0('*', taxon, '*'), levels = paste0('*', taxon_order_s8, '*')))

saveRDS(
  list(
    panelA = panelA_df_s8,
    panelB = panelB_df_s8,
    panelC = panelC_df_s8,
    bird2025_ref = bird2025_ref_s8
  ),
  'literature_comparison.rds'
)
