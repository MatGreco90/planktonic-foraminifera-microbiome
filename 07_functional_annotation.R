# Functional annotation of prokaryotic OTUs with FAPROTAX (microeco), and
# differential abundance of functions between host-prevalent OTUs in foraminifera
# and the ocean (edgeR).
#
# Input:  ps_forams_tara_prok.rds, prevalence_host_vs_ocean.rds
# Output: faprotax.rds, edger_functions.rds,
#         Table_S7.csv, Table_S18.csv

library(tidyverse)
library(phyloseq)
library(microeco)
library(file2meco)
library(edgeR)


# FAPROTAX annotation; functions irrelevant to marine plankton are removed (Table S7)

full_prok_subset <- readRDS('ps_forams_tara_prok.rds')

meco_full_prok <- phyloseq2meco(full_prok_subset)
full_meco_prok_faprotax <- trans_func$new(dataset = meco_full_prok)
full_meco_prok_faprotax$for_what <- "prok"
full_meco_prok_faprotax$cal_func(prok_database = "FAPROTAX")

full_tax_table_prok <- as.data.frame(tax_table(full_prok_subset)) %>%
  rownames_to_column('OTU')

to_remove <- c(
  "animal_parasites_or_symbionts",
  "human_associated",
  "human_gut",
  "human_pathogens_all",
  "mammal_gut",
  "intracellular_parasites",
  "ligninolysis",
  "xylanolysis",
  "cellulolysis",
  "invertebrate_parasites",
  "human_pathogens_septicemia",
  "human_pathogens_pneumonia",
  "human_pathogens_nosocomia",
  "human_pathogens_meningitis",
  "human_pathogens_gastroenteritis",
  "human_pathogens_diarrhea",
  "fish_parasites",
  "plant_pathogen"
)

full_df_ann_prok_func_faprotax <- as.data.frame(
  full_meco_prok_faprotax$res_func
) %>%
  rownames_to_column('OTU') %>%
  pivot_longer(
    2:ncol(.),
    names_to = 'metabolic_fun',
    values_to = 'presence'
  ) %>%
  left_join(full_tax_table_prok, by = 'OTU') %>%
  filter(!metabolic_fun %in% to_remove)

saveRDS(full_df_ann_prok_func_faprotax, 'faprotax.rds')

full_useful_ann_df <- full_df_ann_prok_func_faprotax %>% select(1:3)

full_fun_mat <- as.data.frame(otu_table(full_prok_subset)) %>%
  rownames_to_column('OTU') %>%
  left_join(full_useful_ann_df, by = 'OTU') %>%
  filter(presence > 0) %>%
  select(-presence) %>%
  pivot_longer(2:168, names_to = 'Sample', values_to = 'Abundance') %>%
  group_by(Sample, metabolic_fun) %>%
  summarise(Abundance = sum(Abundance), .groups = "drop") %>%
  pivot_wider(
    names_from = metabolic_fun,
    values_from = Abundance,
    values_fill = 0
  ) %>%
  column_to_rownames("Sample")

saveRDS(full_fun_mat, 'faprotax_function_matrix.rds')

# Host-prevalent OTUs: more prevalent in foraminifera than in the ocean (BH-adjusted p < 0.05)

prev_df <- readRDS('prevalence_host_vs_ocean.rds')

host_prev_prok <- prev_df %>% filter(padj < 0.05, diff > 0) %>% pull(OTU)

# Function counts summed over host-prevalent OTUs per sample; edgeR exact test, foraminifera vs. ocean

ann_prok_faprotax <- readRDS('faprotax.rds') %>%
  filter(presence > 0) %>%
  select(OTU, metabolic_fun)

full_prok_subset <- readRDS('ps_forams_tara_prok.rds')
full.prok.melt <- psmelt(full_prok_subset)

fun_mat <- full.prok.melt %>%
  filter(OTU %in% host_prev_prok) %>%
  left_join(ann_prok_faprotax, by = 'OTU') %>%
  filter(!is.na(metabolic_fun)) %>%
  group_by(Sample, metabolic_fun) %>%
  summarise(sum_fun = sum(Abundance), .groups = 'drop') %>%
  pivot_wider(names_from = Sample, values_from = sum_fun, values_fill = 0) %>%
  column_to_rownames('metabolic_fun') %>%
  as.matrix()

fun_mat[is.na(fun_mat)] <- 0
fun_mat <- round(fun_mat)

meta_edgeR <- data.frame(Sample = colnames(fun_mat)) %>%
  mutate(
    sample_origin = if_else(grepl('jl', Sample), 'Foraminifera', 'Ocean')
  ) %>%
  column_to_rownames('Sample')

keep_samples <- colSums(fun_mat) > 0
fun_mat <- fun_mat[, keep_samples]
meta_edgeR <- meta_edgeR[keep_samples, , drop = FALSE]

group <- relevel(factor(meta_edgeR$sample_origin), ref = 'Ocean')
y <- DGEList(counts = fun_mat, group = group)
keep <- rowSums(fun_mat > 0) >= 2
y <- y[keep, , keep.lib.sizes = FALSE]
y <- calcNormFactors(y)
y <- estimateCommonDisp(y)
y <- estimateTagwiseDisp(y)
res <- exactTest(y, pair = c('Ocean', 'Foraminifera'))

edgeR_res <- topTags(res, n = Inf)$table %>%
  rownames_to_column('metabolic_fun') %>%
  mutate(
    Direction = if_else(logFC > 0, 'Enriched_in_Host', 'Enriched_in_Ocean'),
    Significant = FDR < 0.05
  )

saveRDS(
  edgeR_res,
  'edger_functions.rds'
)

# Table S7: excluded FAPROTAX categories

excluded_faprotax <- data.frame(excluded_faprotax_category = to_remove)

write.csv(excluded_faprotax, 'Table_S7.csv', row.names = FALSE)

# Table S18: edgeR results for all functions

edger_table <- readRDS(
  'edger_functions.rds'
)

write.csv(edger_table, 'Table_S18.csv', row.names = FALSE)
