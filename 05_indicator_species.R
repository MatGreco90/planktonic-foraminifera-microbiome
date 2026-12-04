# Indicator species analysis (IndVal, indicspecies) for clade and habitat,
# separately for eukaryotic and prokaryotic OTUs.
#
# Input:  ps_forams.rds
# Output: indicator_species.rds, Table_S16.csv

library(tidyverse)
library(phyloseq)
library(indicspecies)


phy_obj_raw <- readRDS('ps_forams.rds')

run_indicspecies <- function(ps_subset, group_var, subset_label, index_labels) {
  rel <- microbiome::transform(ps_subset, "compositional")
  melt_df <- psmelt(rel)

  wide <- melt_df %>%
    select(OTU, Abundance, Sample, all_of(group_var)) %>%
    pivot_wider(names_from = OTU, values_from = Abundance)

  abund <- wide[, 3:ncol(wide)]
  group <- wide[[group_var]]

  set.seed(123)
  res <- multipatt(
    abund,
    group,
    func = "IndVal.g",
    duleg = TRUE,
    control = how(nperm = 9999)
  )
  res$sign$p.value.fdr <- p.adjust(res$sign$p.value, method = "fdr")

  res$sign %>%
    rownames_to_column('OTU') %>%
    mutate(index = index_labels[as.character(index)]) %>%
    select(OTU, index, stat, p.value, p.value.fdr) %>%
    mutate(subset = subset_label)
}

ps_full_euk <- subset_taxa(phy_obj_raw, domain == "Eukaryota")
ps_full_prok <- subset_taxa(phy_obj_raw, domain != "Eukaryota")

inv_euk_clade_df <- run_indicspecies(
  ps_full_euk,
  'clade',
  'Euk',
  c('1' = 'Microperforates', '2' = 'Non-Spinose', '3' = 'Spinose')
)
inv_euk_hab_df <- run_indicspecies(
  ps_full_euk,
  'habitat',
  'Euk',
  c('1' = 'Deep_dweller', '2' = 'Surface_dweller')
)
inv_prok_clade_df <- run_indicspecies(
  ps_full_prok,
  'clade',
  'Prok',
  c('1' = 'Microperforates', '2' = 'Non-Spinose', '3' = 'Spinose')
)
inv_prok_hab_df <- run_indicspecies(
  ps_full_prok,
  'habitat',
  'Prok',
  c('1' = 'Deep_dweller', '2' = 'Surface_dweller')
)

taxinfo_df <- as.data.frame(tax_table(phy_obj_raw)) %>%
  rownames_to_column('OTU')

tot_res_indic_spec <- bind_rows(
  inv_euk_clade_df,
  inv_euk_hab_df,
  inv_prok_clade_df,
  inv_prok_hab_df
) %>%
  left_join(taxinfo_df, by = 'OTU')

saveRDS(tot_res_indic_spec, 'indicator_species.rds')

# Table S16: indicator OTUs

tot_res_indic_spec_s10 <- readRDS('indicator_species.rds')

write.csv(
  tot_res_indic_spec_s10,
  'Table_S16.csv',
  row.names = FALSE
)
