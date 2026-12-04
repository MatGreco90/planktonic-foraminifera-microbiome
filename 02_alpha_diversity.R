# Alpha diversity: rarefaction, observed richness, Chao1 and Shannon for total,
# eukaryotic and prokaryotic communities; group comparisons with chloroplast metrics.
#
# Input:  ps_forams.rds, chloroplast.rds
# Output: alpha_*.rds, Table_S11.csv, Table_S12.csv

library(tidyverse)
library(phyloseq)
library(microbiome)
library(rstatix)


# Rarefy each community to its minimum depth (no replacement, seed 23) and compute alpha diversity

physeq_tot <- readRDS('ps_forams.rds')

phylo_obj_rarefied <- rarefy_even_depth(
  physeq_tot,
  rngseed = 23,
  sample.size = min(sample_sums(physeq_tot)),
  replace = FALSE
)
saveRDS(phylo_obj_rarefied, 'rarefied_total.rds')

alpha_tab <- microbiome::alpha(phylo_obj_rarefied, index = "all")
saveRDS(alpha_tab, 'alpha_total.rds')

ps_full_euk <- subset_taxa(physeq_tot, domain == "Eukaryota")
phylo_euk_rarefied <- rarefy_even_depth(
  ps_full_euk,
  rngseed = 23,
  sample.size = min(sample_sums(ps_full_euk)),
  replace = FALSE
)
saveRDS(phylo_euk_rarefied, 'rarefied_euk.rds')

alpha_tab_euk <- microbiome::alpha(phylo_euk_rarefied, index = "all")
saveRDS(alpha_tab_euk, 'alpha_euk.rds')

ps_full_prok <- subset_taxa(physeq_tot, domain != "Eukaryota")
phylo_prok_rarefied <- rarefy_even_depth(
  ps_full_prok,
  rngseed = 23,
  sample.size = min(sample_sums(ps_full_prok)),
  replace = FALSE
)
saveRDS(phylo_prok_rarefied, 'rarefied_prok.rds')

alpha_tab_prok <- microbiome::alpha(phylo_prok_rarefied, index = "all")
saveRDS(alpha_tab_prok, 'alpha_prok.rds')

# Per-pool alpha diversity and chloroplast metrics (Table S11)

chl_per_pool <- readRDS('chloroplast.rds')

alpha_euk_per_pool <- readRDS('alpha_euk.rds') %>%
  rownames_to_column('Sample') %>%
  select(Sample, observed, chao1, diversity_shannon) %>%
  rename(
    observed_euk = observed,
    chao1_euk = chao1,
    shannon_euk = diversity_shannon
  )

alpha_prok_per_pool <- readRDS('alpha_prok.rds') %>%
  rownames_to_column('Sample') %>%
  select(Sample, observed, chao1, diversity_shannon) %>%
  rename(
    observed_prok = observed,
    chao1_prok = chao1,
    shannon_prok = diversity_shannon
  )

alpha_tot_per_pool <- readRDS('alpha_total.rds') %>%
  rownames_to_column('Sample') %>%
  select(Sample, observed, chao1, diversity_shannon) %>%
  rename(
    observed_tot = observed,
    chao1_tot = chao1,
    shannon_tot = diversity_shannon
  )

alpha_per_pool <- chl_per_pool %>%
  left_join(alpha_tot_per_pool, by = 'Sample') %>%
  left_join(alpha_euk_per_pool, by = 'Sample') %>%
  left_join(alpha_prok_per_pool, by = 'Sample') %>%
  mutate(
    habitat = case_when(
      grepl('SUR', habitat) ~ 'Surface-dwellers',
      grepl('DEEP', habitat) ~ 'Deep-dwellers',
      .default = habitat
    ),
    photosymbiosis = if_else(grepl('NO', symbiosis), 'Absent', 'Present')
  )

write.csv(alpha_per_pool, 'Table_S11.csv', row.names = FALSE)

# Dunn test (clade) and Wilcoxon test (habitat, photosymbiosis), BH-adjusted (Table S12)

alpha_long <- alpha_per_pool %>%
  pivot_longer(
    cols = c(
      chl_relab,
      chl_richness,
      chao1_tot,
      chao1_euk,
      chao1_prok,
      observed_tot,
      observed_euk,
      observed_prok,
      shannon_tot,
      shannon_euk,
      shannon_prok
    ),
    names_to = 'Response',
    values_to = 'Value'
  ) %>%
  pivot_longer(
    cols = c(clade, habitat, photosymbiosis),
    names_to = 'Grouping',
    values_to = 'Group'
  ) %>%
  filter(!is.na(Group), !is.na(Value))

run_group_test <- function(d) {
  n_grps <- n_distinct(d$Group)
  if (n_grps > 2) {
    dunn_test(d, Value ~ Group) %>% mutate(test = 'Dunn')
  } else {
    wilcox_test(d, Value ~ Group) %>% mutate(test = 'Wilcoxon')
  }
}

alpha_tests <- alpha_long %>%
  group_by(Response, Grouping) %>%
  group_modify(~ run_group_test(.x)) %>%
  ungroup() %>%
  group_by(Response, Grouping) %>%
  mutate(p.adj = p.adjust(p, method = 'BH')) %>%
  ungroup() %>%
  select(-p.adj.signif)

write.csv(alpha_tests, 'Table_S12.csv', row.names = FALSE)
