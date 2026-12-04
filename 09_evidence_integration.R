# Integration of four evidence streams for each host-enriched function:
# (i) enrichment (edgeR), (ii) occupancy of the OTUs carrying it, (iii) mean KEGG
# module completeness of the matching pathway classes across MAGs, and
# (iv) functional redundancy (effective number of carriers, inverse Simpson).
#
# Input:  ps_forams.rds, faprotax.rds, occupancy.rds,
#         edger_functions.rds, Supplementary Table S3 (KEGG module completeness)
# Output: evidence_matrix.rds, redundancy_per_sample.rds, Table_S19.csv

library(tidyverse)
library(phyloseq)
library(readxl)


# Prokaryotic OTUs in foraminifera, their FAPROTAX functions and occupancy

physeq_foram <- readRDS('ps_forams.rds') |>
  subset_taxa(domain != 'Eukaryota')

foram_long <- psmelt(physeq_foram) |>
  filter(Abundance > 0) |>
  select(OTU, Sample, Abundance, species, clade, habitat, symbiosis)

foram_otus <- unique(foram_long$OTU)

ann_prok_faprotax <- readRDS('faprotax.rds') |>
  filter(presence > 0) |>
  select(OTU, metabolic_fun)

occ_prok <- readRDS('occupancy.rds')$prok |>
  select(OTU, occupancy, occupancy_class)

# KEGG module completeness per MAG (Table S3), pathway classes shortened

dram_raw <- read_excel('Supplementary_Tables.xlsx', sheet = 'Table S3') |>
  mutate(
    pathway_class_short = gsub(
      'Pathway modules; .*; |Signature modules; .*; ',
      '',
      pathway_class
    )
  )

# (i) Host-enriched functions from edgeR

edgeR_res <- readRDS(
  'edger_functions.rds'
)

sig_funs <- edgeR_res |>
  filter(Significant, Direction == 'Enriched_in_Host') |>
  select(metabolic_fun, logFC, FDR)

# (ii) Occupancy of carrier OTUs

ev_occupancy <- ann_prok_faprotax |>
  filter(metabolic_fun %in% sig_funs$metabolic_fun, OTU %in% foram_otus) |>
  left_join(occ_prok, by = 'OTU') |>
  group_by(metabolic_fun) |>
  summarise(
    n_otus_total = n_distinct(OTU),
    mean_occupancy = mean(occupancy, na.rm = TRUE),
    max_occupancy = max(occupancy, na.rm = TRUE),
    pct_high_occ = mean(occupancy_class == 'High (>=50%)', na.rm = TRUE) * 100,
    .groups = 'drop'
  )

# (iii) MAG module completeness for the pathway classes matching each function

fun_to_dram <- tribble(
  ~metabolic_fun                  , ~pathway_class_short              ,
  'nitrogen_respiration'          , 'Nitrogen metabolism'             ,
  'nitrate_respiration'           , 'Nitrogen metabolism'             ,
  'aerobic_chemoheterotrophy'     , 'Central carbohydrate metabolism' ,
  'aerobic_chemoheterotrophy'     , 'ATP synthesis'                   ,
  'aromatic_compound_degradation' , 'Aromatics degradation'
)

ev_dram <- dram_raw |>
  filter(pathway_class_short %in% fun_to_dram$pathway_class_short) |>
  left_join(
    fun_to_dram,
    by = 'pathway_class_short',
    relationship = 'many-to-many'
  ) |>
  group_by(metabolic_fun) |>
  summarise(
    dram_mean_completeness = mean(completeness),
    dram_pct_bins_75 = mean(completeness >= 75) * 100,
    n_modules = n_distinct(module_accession),
    .groups = 'drop'
  )

# (iv) Redundancy: effective number of carriers per pool (inverse Simpson), averaged

ev_redundancy <- ann_prok_faprotax |>
  filter(metabolic_fun %in% sig_funs$metabolic_fun, OTU %in% foram_otus) |>
  inner_join(foram_long, by = 'OTU') |>
  group_by(metabolic_fun, Sample) |>
  mutate(rel_ab_within_guild = Abundance / sum(Abundance)) |>
  summarise(
    n_otus_per_sample = n_distinct(OTU),
    inv_simpson_per_sample = 1 / sum(rel_ab_within_guild^2),
    .groups = 'drop'
  ) |>
  group_by(metabolic_fun) |>
  summarise(
    mean_otus_per_sample = mean(n_otus_per_sample),
    mean_inv_simpson = mean(inv_simpson_per_sample),
    sd_inv_simpson = sd(inv_simpson_per_sample),
    .groups = 'drop'
  )

evidence_matrix <- sig_funs |>
  left_join(ev_occupancy, by = 'metabolic_fun') |>
  left_join(ev_dram, by = 'metabolic_fun') |>
  left_join(ev_redundancy, by = 'metabolic_fun')

saveRDS(evidence_matrix, 'evidence_matrix.rds')

# Effective number of carriers per pool, kept for Figure 4D

redund_per_sample <- ann_prok_faprotax |>
  filter(metabolic_fun %in% sig_funs$metabolic_fun, OTU %in% foram_otus) |>
  inner_join(foram_long, by = 'OTU') |>
  group_by(metabolic_fun, Sample) |>
  mutate(rel_ab_within_guild = Abundance / sum(Abundance)) |>
  summarise(
    inv_simpson = 1 / sum(rel_ab_within_guild^2),
    .groups = 'drop'
  ) |>
  mutate(fun_label = gsub('_', ' ', metabolic_fun))

fun_levels <- unique(redund_per_sample$fun_label)
nitrogen_first <- c(
  sort(fun_levels[grepl('nitrogen|nitrate', fun_levels)]),
  sort(fun_levels[!grepl('nitrogen|nitrate', fun_levels)])
)
redund_per_sample <- redund_per_sample |>
  mutate(fun_label = factor(fun_label, levels = nitrogen_first))

saveRDS(redund_per_sample, 'redundancy_per_sample.rds')

# Table S19: evidence matrix

evidence_matrix_s13 <- readRDS('evidence_matrix.rds')

write.csv(evidence_matrix_s13, 'Table_S19.csv', row.names = FALSE)
