# Load the Zenodo tables into the phyloseq objects used by the other scripts,
# and summarise the sampling design.
#
# Input (Zenodo):
#   OTU_matrix_with_taxonomy.csv                       foraminifera pools, curated OTU counts
#   OTU_matrix_with_taxonomy_foram_plus_Tara_prok.csv  foraminifera + Tara Oceans, prokaryotes
#   OTU_matrix_foram_plus_Tara_prok_sample_type.csv    sample type of each column above
#   OTU_matrix_chloroplast.csv                         chloroplast OTUs removed during curation
#   per_pool_metadata.csv                              host species, clade, habitat, photosymbiosis
# Output:
#   ps_forams.rds, ps_forams_tara_prok.rds, chloroplast.rds
#   Table_S6.csv   design summary
#
# The curated matrices exclude reads assigned to unaligned/unassigned categories,
# foraminifera, mitochondria, chloroplasts and non-target metazoan/plant lineages.

library(tidyverse)
library(phyloseq)
library(microbiome)


# Host metadata, coded as used throughout the analysis scripts
meta <- read.csv('per_pool_metadata.csv') %>%
  transmute(
    pool_id,
    species,
    clade,
    macroperforate = if_else(clade == 'Microperforates', 'NO', 'YES'),
    symbiosis = if_else(photosymbiosis == 'Present', 'YES', 'NO'),
    habitat = if_else(habitat == 'Deep-dwellers', 'DEEP', 'SURFACE')
  )

# OTU matrix (counts + taxonomy) -> phyloseq
otu_matrix_to_phyloseq <- function(m, sample_df) {
  counts <- m %>% select(-(domain:genus)) %>% column_to_rownames('OTU') %>% as.matrix()
  storage.mode(counts) <- 'double'
  tax <- m %>% select(OTU, domain:genus) %>% column_to_rownames('OTU') %>% as.matrix()
  phyloseq(otu_table(counts, taxa_are_rows = TRUE), tax_table(tax), sample_data(sample_df))
}

# Foraminifera pools
forams <- read.csv('OTU_matrix_with_taxonomy.csv', check.names = FALSE)
ps_forams <- otu_matrix_to_phyloseq(forams, meta %>% column_to_rownames('pool_id'))
saveRDS(ps_forams, 'ps_forams.rds')

# Foraminifera + Tara Oceans prokaryotes
sample_type <- read.csv('OTU_matrix_foram_plus_Tara_prok_sample_type.csv')
meta_tara <- sample_type %>%
  left_join(
    meta %>%
      transmute(sample_id = paste0(pool_id, '_metagenome_bins'), species, clade, habitat),
    by = 'sample_id'
  ) %>%
  column_to_rownames('sample_id')
tara <- read.csv('OTU_matrix_with_taxonomy_foram_plus_Tara_prok.csv', check.names = FALSE)
ps_forams_tara_prok <- otu_matrix_to_phyloseq(tara, meta_tara)
saveRDS(ps_forams_tara_prok, 'ps_forams_tara_prok.rds')

# Chloroplasts: relative abundance (% of reads) and number of chloroplast OTUs per pool,
# from the curated matrix with the chloroplast OTUs added back
chl <- read.csv('OTU_matrix_chloroplast.csv', check.names = FALSE)
physeq_tot_chl <- otu_matrix_to_phyloseq(bind_rows(forams, chl), meta %>% column_to_rownames('pool_id'))

ps.rel.chl.melt <- psmelt(microbiome::transform(physeq_tot_chl, 'compositional'))

rel_ab_chl <- ps.rel.chl.melt %>%
  mutate(new_tax = if_else(order == 'Chloroplast', 'Chloroplast', 'Other')) %>%
  group_by(Sample, new_tax) %>%
  summarise(chl_relab = sum(Abundance) * 100, .groups = 'drop') %>%
  filter(new_tax == 'Chloroplast') %>%
  select(-new_tax)

rich_chl <- ps.rel.chl.melt %>%
  mutate(new_tax = if_else(order == 'Chloroplast', 'Chloroplast', 'Other')) %>%
  filter(new_tax == 'Chloroplast', Abundance > 0) %>%
  count(Sample, name = 'chl_richness')

meta_df_chl <- ps.rel.chl.melt %>%
  select(Sample, species, clade, symbiosis, habitat) %>%
  distinct()

chl_df <- rel_ab_chl %>%
  left_join(rich_chl, by = 'Sample') %>%
  left_join(meta_df_chl, by = 'Sample')
saveRDS(chl_df, 'chloroplast.rds')

# Design summary: pools per species, clade, habitat and photosymbiosis (Table S6)

table_s2_design <- meta %>%
  mutate(
    habitat = case_when(
      grepl('SUR', habitat) ~ 'Surface-dwellers',
      grepl('DEEP', habitat) ~ 'Deep-dwellers',
      .default = habitat
    ),
    photosymbiosis = if_else(grepl('NO', symbiosis), 'Absent', 'Present')
  ) %>%
  group_by(species, clade, habitat, photosymbiosis) %>%
  summarise(n_pools = n(), .groups = 'drop') %>%
  arrange(clade, habitat, species)

write.csv(table_s2_design, 'Table_S6.csv', row.names = FALSE)
