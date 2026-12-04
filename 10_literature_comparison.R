# Species-matched comparison with published foraminiferal microbiome studies:
# taxa reported for N. incompta, N. pachyderma (Baffin Bay) and G. bulloides,
# looked up in the same host species here.
#
# Input:  ps_forams_tara_prok.rds
# Output: literature_comparison.rds

library(tidyverse)
library(phyloseq)


ps_full_prok <- readRDS('ps_forams_tara_prok.rds')
tax_df <- as.data.frame(tax_table(ps_full_prok)) %>%
  rownames_to_column('OTU')

md <- as(sample_data(ps_full_prok), 'data.frame') %>% rownames_to_column('sample')
mat <- as(otu_table(ps_full_prok), 'matrix')
if (!taxa_are_rows(ps_full_prok)) mat <- t(mat)
relabund <- sweep(mat, 2, colSums(mat), '/') * 100
foram_samples <- md %>% filter(sample_type == 'Foraminifera') %>% pull(sample)

relabund_long <- as.data.frame(relabund[, foram_samples, drop = FALSE]) %>%
  rownames_to_column('OTU') %>%
  pivot_longer(-OTU, names_to = 'sample', values_to = 'rel_abund') %>%
  left_join(tax_df %>% select(OTU, family, order, genus), by = 'OTU') %>%
  left_join(md %>% select(sample, species), by = 'sample')

panelA_df <- relabund_long %>%
  filter(species == 'Neogloboquadrina incompta', order %in% c('Alteromonadales', 'Vibrionales')) %>%
  group_by(sample) %>% summarise(pct = sum(rel_abund), .groups = 'drop') %>%
  mutate(sample_label = c('JL-19', 'JL-20')[match(sample, sort(unique(sample)))])

npach_samples_all <- md %>% filter(species == 'Neogloboquadrina pachyderma') %>% pull(sample)
npach_samples_baffin <- intersect(npach_samples_all, c('jl3_metagenome_bins', 'jl4_metagenome_bins'))
npach_core_genera <- c('Pseudoalteromonas', 'Paraglaciecola', 'Tenacibaculum', 'Bradyrhizobium')

check_occ <- function(samples) {
  out <- map_dfr(npach_core_genera, function(g) {
    otus <- tax_df %>% filter(genus == g) %>% pull(OTU)
    sub <- mat[rownames(mat) %in% otus, samples, drop = FALSE]
    tibble(taxon = g, n_present = sum(colSums(sub) > 0), n_samples = length(samples), n_reads = sum(sub))
  })
  halieaceae_otus <- tax_df %>% filter(family == 'Halieaceae') %>% pull(OTU)
  sub <- mat[rownames(mat) %in% halieaceae_otus, samples, drop = FALSE]
  bind_rows(out, tibble(taxon = 'Halieaceae', n_present = sum(colSums(sub) > 0), n_samples = length(samples), n_reads = sum(sub)))
}

npach_core_occ <- check_occ(npach_samples_baffin) %>% mutate(pct_pools = 100 * n_present / n_samples)

panelC_df <- relabund_long %>%
  filter(species == 'Globigerina bulloides', grepl('Synechococcus|Cyanobium', genus, ignore.case = TRUE)) %>%
  group_by(sample) %>% summarise(pct = sum(rel_abund), .groups = 'drop') %>%
  mutate(sample_label = c('JL-01', 'JL-02')[match(sample, sort(unique(sample)))])

# Published values (Bird et al. 2025, N. pachyderma core taxa)

bird2025_taxa <- tribble(
  ~taxon,               ~ref_pct,
  'Pseudoalteromonas',  25 / 28 * 100,
  'Paraglaciecola',     25 / 28 * 100,
  'Tenacibaculum',      24 / 28 * 100,
  'Halieaceae',         26 / 28 * 100,
  'Bradyrhizobium',     23 / 28 * 100
)

taxon_order <- rev(c('Pseudoalteromonas', 'Paraglaciecola', 'Tenacibaculum', 'Halieaceae', 'Bradyrhizobium'))
panelB_df <- npach_core_occ %>%
  left_join(bird2025_taxa, by = 'taxon') %>%
  mutate(taxon = factor(paste0('*', taxon, '*'), levels = paste0('*', taxon_order, '*')))
bird2025_taxa <- bird2025_taxa %>%
  mutate(taxon = factor(paste0('*', taxon, '*'), levels = paste0('*', taxon_order, '*')))

saveRDS(
  list(
    panelA = panelA_df,
    panelB = panelB_df,
    panelC = panelC_df,
    bird2025_ref = bird2025_taxa
  ),
  'literature_comparison.rds'
)
