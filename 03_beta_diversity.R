# Beta diversity: CLR/Aitchison PCoA, library-size check, PERMANOVA, betadisper,
# variance partitioning and partial dbRDA; sensitivity to zero handling
# (Bray-Curtis and Jaccard on relative abundances).
#
# Input:  ps_forams.rds, Zenodo per_pool_metadata.csv (total reads)
# Output: *.rds (ordinations, tests),
#         Table_1.csv, Table_2.csv, Table_S8.csv, Table_S13.csv, Table_S14.csv, Table_S15.csv

library(tidyverse)
library(phyloseq)
library(microbiome)
library(vegan)


# CLR transformation and PCoA on Euclidean (Aitchison) distance: all OTUs, eukaryotes, prokaryotes

phy_obj_raw <- readRDS('ps_forams.rds')
phy_obj_clr <- microbiome::transform(phy_obj_raw, 'clr')

full_ord <- ordinate(phy_obj_clr, "PCoA", "euclidean")
saveRDS(full_ord, 'pcoa_clr_all.rds')

ps_full_euk <- subset_taxa(phy_obj_raw, domain == "Eukaryota")
euk_phy_obj_clr <- microbiome::transform(ps_full_euk, 'clr')
euk_full_ord <- ordinate(euk_phy_obj_clr, "PCoA", "euclidean")
saveRDS(euk_full_ord, 'pcoa_clr_euk.rds')

ps_full_prok <- subset_taxa(phy_obj_raw, domain != "Eukaryota")
prk_phy_obj_clr <- microbiome::transform(ps_full_prok, 'clr')
prok_full_ord <- ordinate(prk_phy_obj_clr, "PCoA", "euclidean")
saveRDS(prok_full_ord, 'pcoa_clr_prok.rds')

metadata <- as(sample_data(phy_obj_clr), "data.frame")

# Library size vs. host groups: total reads and prokaryotic read fraction per pool

qc_dat <- read.csv('per_pool_metadata.csv') %>%
  transmute(sample = pool_id, total_reads)

bacterial_load <- metadata
bacterial_load$total_reads <- qc_dat$total_reads[match(
  rownames(bacterial_load),
  qc_dat$sample
)]
bacterial_load$prok_reads <- sample_sums(ps_full_prok)[rownames(bacterial_load)]
bacterial_load$prok_frac <- bacterial_load$prok_reads /
  bacterial_load$total_reads

saveRDS(bacterial_load, 'library_size.rds')

# PERMANOVA (9,999 permutations) for clade, habitat and photosymbiosis

distance_matrices <- list(
  Full = distance(phy_obj_clr, method = "euclidean"),
  Eukaryotes = distance(euk_phy_obj_clr, method = "euclidean"),
  Prokaryotes = distance(prk_phy_obj_clr, method = "euclidean")
)

grouping_vars <- c("clade", "habitat", "symbiosis")

run_permanova <- function(dist_matrix, metadata, grouping_vars, n_perm = 9999) {
  results <- lapply(grouping_vars, function(var) {
    formula <- as.formula(paste("dist_matrix ~", var))
    adonis_res <- adonis2(formula, data = metadata, permutations = n_perm)
    res <- adonis_res[1, ]
    data.frame(Variable = var, F = res$F, R2 = res$R2, p_value = res$`Pr(>F)`)
  }) %>%
    bind_rows()
  results$padj <- p.adjust(results$p_value, method = "fdr")
  results
}

all_results <- lapply(names(distance_matrices), function(name) {
  res <- run_permanova(distance_matrices[[name]], metadata, grouping_vars)
  res$Distance <- name
  res
}) %>%
  bind_rows()

saveRDS(all_results, 'permanova.rds')

# Homogeneity of dispersion (betadisper + permutest)

run_betadisper <- function(
  dist_matrix,
  metadata,
  grouping_vars,
  n_perm = 9999
) {
  per_sample <- list()
  results <- lapply(grouping_vars, function(var) {
    bd <- betadisper(dist_matrix, factor(metadata[[var]]))
    pt <- permutest(bd, permutations = n_perm)
    per_sample[[var]] <<- data.frame(
      Sample = names(bd$distances),
      Variable = var,
      Group = as.character(factor(metadata[[var]])),
      distance_to_centroid = as.numeric(bd$distances)
    )
    data.frame(
      Variable = var,
      F = pt$tab$F[1],
      p_value = pt$tab$`Pr(>F)`[1],
      group_mean_distances = paste(
        sprintf('%s=%.3f', names(bd$group.distances), bd$group.distances),
        collapse = '; '
      )
    )
  }) %>%
    bind_rows()
  list(summary = results, distances = bind_rows(per_sample))
}

betadisper_by_matrix <- lapply(names(distance_matrices), function(name) {
  run_betadisper(distance_matrices[[name]], metadata, grouping_vars)
})
names(betadisper_by_matrix) <- names(distance_matrices)

betadisper_results <- lapply(names(betadisper_by_matrix), function(name) {
  res <- betadisper_by_matrix[[name]]$summary
  res$Distance <- name
  res
}) %>%
  bind_rows()

betadisper_distances <- lapply(names(betadisper_by_matrix), function(name) {
  res <- betadisper_by_matrix[[name]]$distances
  res$Distance <- name
  res
}) %>%
  bind_rows()

saveRDS(betadisper_results, 'betadisper.rds')
saveRDS(betadisper_distances, 'betadisper_distances.rds')

# Variance partitioning (clade, habitat, photosymbiosis)

otu_samples_rows <- function(ps_clr) {
  m <- as(otu_table(ps_clr), 'matrix')
  if (taxa_are_rows(ps_clr)) {
    m <- t(m)
  }
  m
}

run_varpart <- function(ps_clr, metadata, label) {
  otu_mat <- otu_samples_rows(ps_clr)
  metadata <- metadata[rownames(otu_mat), , drop = FALSE]

  X_clade <- model.matrix(~clade, data = metadata)[, -1, drop = FALSE]
  X_habitat <- model.matrix(~habitat, data = metadata)[, -1, drop = FALSE]
  X_symbiosis <- model.matrix(~symbiosis, data = metadata)[, -1, drop = FALSE]

  vp <- varpart(otu_mat, X_clade, X_habitat, X_symbiosis)
  cat('\n--- Variation partitioning:', label, '---\n')
  print(vp)
  vp
}

vp_full <- run_varpart(phy_obj_clr, metadata, 'All OTUs')
vp_euk <- run_varpart(euk_phy_obj_clr, metadata, 'Eukaryotes')
vp_prok <- run_varpart(prk_phy_obj_clr, metadata, 'Prokaryotes')

saveRDS(
  list(full = vp_full, euk = vp_euk, prok = vp_prok),
  'varpart.rds'
)

indfract_table <- bind_rows(
  as.data.frame(vp_full$part$indfract) %>%
    mutate(Matrix = 'Full', Fraction = rownames(vp_full$part$indfract)),
  as.data.frame(vp_euk$part$indfract) %>%
    mutate(Matrix = 'Eukaryotes', Fraction = rownames(vp_euk$part$indfract)),
  as.data.frame(vp_prok$part$indfract) %>%
    mutate(Matrix = 'Prokaryotes', Fraction = rownames(vp_prok$part$indfract))
) %>%
  relocate(Matrix, Fraction)

saveRDS(indfract_table, 'varpart_fractions.rds')

# Partial dbRDA: each factor conditioned on the others

run_partial_rda <- function(ps_clr, metadata, label, n_perm = 9999) {
  otu_mat <- otu_samples_rows(ps_clr)
  meta_d <- metadata[rownames(otu_mat), , drop = FALSE]

  X_clade <- model.matrix(~clade, meta_d)[, -1, drop = FALSE]
  X_habitat <- model.matrix(~habitat, meta_d)[, -1, drop = FALSE]
  X_symbiosis <- model.matrix(~symbiosis, meta_d)[, -1, drop = FALSE]

  row_from <- function(term_name, cond_name, mod) {
    a <- anova.cca(mod, permutations = n_perm)[1, ]
    var_col <- if ('Variance' %in% names(a)) 'Variance' else 'SumOfSqs'
    data.frame(
      Matrix = label,
      Term = term_name,
      ConditionedOn = cond_name,
      Df = a$Df,
      Variance = a[[var_col]],
      F = a$F,
      p_value = a[['Pr(>F)']],
      Adj_R2 = RsquareAdj(mod)$adj.r.squared
    )
  }

  m_habitat <- rda(otu_mat ~ X_habitat + Condition(X_clade))
  m_clade <- rda(otu_mat ~ X_clade + Condition(X_habitat))
  m_habitat_full <- rda(
    otu_mat ~ X_habitat + Condition(cbind(X_clade, X_symbiosis))
  )
  m_clade_full <- rda(
    otu_mat ~ X_clade + Condition(cbind(X_habitat, X_symbiosis))
  )
  m_symbiosis <- rda(
    otu_mat ~ X_symbiosis + Condition(cbind(X_clade, X_habitat))
  )

  bind_rows(
    row_from('habitat', 'clade', m_habitat),
    row_from('clade', 'habitat', m_clade),
    row_from('habitat', 'clade+symbiosis', m_habitat_full),
    row_from('clade', 'habitat+symbiosis', m_clade_full),
    row_from('symbiosis', 'clade+habitat', m_symbiosis)
  )
}

partial_rda_results <- bind_rows(
  run_partial_rda(phy_obj_clr, metadata, 'Full'),
  run_partial_rda(euk_phy_obj_clr, metadata, 'Eukaryotes'),
  run_partial_rda(prk_phy_obj_clr, metadata, 'Prokaryotes')
)

saveRDS(partial_rda_results, 'partial_dbrda.rds')

# Sparsity of the OTU matrix (proportion of zeros)

ps_raw_sp <- readRDS('ps_forams.rds')
ps_euk_sp <- subset_taxa(ps_raw_sp, domain == 'Eukaryota')
ps_prok_sp <- subset_taxa(ps_raw_sp, domain != 'Eukaryota')
ps_family_sp <- tax_glom(ps_raw_sp, taxrank = 'family', NArm = FALSE)

prop_zero <- function(ps) {
  m <- as(otu_table(ps), 'matrix')
  mean(m == 0)
}

sparsity_table <- tibble(
  matrix = c(
    'Full OTU matrix',
    'Eukaryote OTU matrix',
    'Prokaryote OTU matrix',
    'Family-aggregated matrix (all domains)'
  ),
  n_taxa = c(
    ntaxa(ps_raw_sp),
    ntaxa(ps_euk_sp),
    ntaxa(ps_prok_sp),
    ntaxa(ps_family_sp)
  ),
  n_samples = c(
    nsamples(ps_raw_sp),
    nsamples(ps_euk_sp),
    nsamples(ps_prok_sp),
    nsamples(ps_family_sp)
  ),
  prop_zero = c(
    prop_zero(ps_raw_sp),
    prop_zero(ps_euk_sp),
    prop_zero(ps_prok_sp),
    prop_zero(ps_family_sp)
  )
)

saveRDS(sparsity_table, 'sparsity.rds')

# Zero-handling sensitivity: PERMANOVA and partial dbRDA on Bray-Curtis and Jaccard

ps_rel_full <- microbiome::transform(ps_raw_sp, 'compositional')
ps_rel_euk <- microbiome::transform(ps_euk_sp, 'compositional')
ps_rel_prok <- microbiome::transform(ps_prok_sp, 'compositional')

sens_dist <- list(
  Full_Bray = phyloseq::distance(ps_rel_full, method = 'bray'),
  Full_Jaccard = phyloseq::distance(
    ps_rel_full,
    method = 'jaccard',
    binary = TRUE
  ),
  Eukaryotes_Bray = phyloseq::distance(ps_rel_euk, method = 'bray'),
  Eukaryotes_Jaccard = phyloseq::distance(
    ps_rel_euk,
    method = 'jaccard',
    binary = TRUE
  ),
  Prokaryotes_Bray = phyloseq::distance(ps_rel_prok, method = 'bray'),
  Prokaryotes_Jaccard = phyloseq::distance(
    ps_rel_prok,
    method = 'jaccard',
    binary = TRUE
  )
)

metadata_sens <- as(sample_data(ps_raw_sp), 'data.frame')

sens_permanova <- lapply(names(sens_dist), function(nm) {
  res <- run_permanova(sens_dist[[nm]], metadata_sens, grouping_vars)
  res$Matrix_Method <- nm
  res
}) %>%
  bind_rows()

run_partial_dbrda <- function(dist_matrix, metadata, label, n_perm = 9999) {
  meta_d <- metadata[labels(dist_matrix), , drop = FALSE]

  X_clade <- model.matrix(~clade, meta_d)[, -1, drop = FALSE]
  X_habitat <- model.matrix(~habitat, meta_d)[, -1, drop = FALSE]
  X_symbiosis <- model.matrix(~symbiosis, meta_d)[, -1, drop = FALSE]

  row_from <- function(term_name, cond_name, mod) {
    a <- anova.cca(mod, permutations = n_perm)[1, ]
    var_col <- if ('Variance' %in% names(a)) 'Variance' else 'SumOfSqs'
    data.frame(
      Matrix_Method = label,
      Term = term_name,
      ConditionedOn = cond_name,
      Df = a$Df,
      Variance = a[[var_col]],
      F = a$F,
      p_value = a[['Pr(>F)']],
      Adj_R2 = RsquareAdj(mod)$adj.r.squared
    )
  }

  m_habitat <- dbrda(dist_matrix ~ X_habitat + Condition(X_clade))
  m_clade <- dbrda(dist_matrix ~ X_clade + Condition(X_habitat))
  m_habitat_full <- dbrda(
    dist_matrix ~ X_habitat + Condition(cbind(X_clade, X_symbiosis))
  )
  m_clade_full <- dbrda(
    dist_matrix ~ X_clade + Condition(cbind(X_habitat, X_symbiosis))
  )
  m_symbiosis <- dbrda(
    dist_matrix ~ X_symbiosis + Condition(cbind(X_clade, X_habitat))
  )

  bind_rows(
    row_from('habitat', 'clade', m_habitat),
    row_from('clade', 'habitat', m_clade),
    row_from('habitat', 'clade+symbiosis', m_habitat_full),
    row_from('clade', 'habitat+symbiosis', m_clade_full),
    row_from('symbiosis', 'clade+habitat', m_symbiosis)
  )
}

sens_dbrda <- lapply(names(sens_dist), function(nm) {
  run_partial_dbrda(sens_dist[[nm]], metadata_sens, nm)
}) %>%
  bind_rows()

saveRDS(
  list(permanova = sens_permanova, dbrda = sens_dbrda),
  'zero_handling_tests.rds'
)

bray_ord_full <- ordinate(ps_rel_full, method = 'PCoA', distance = 'bray')
jaccard_ord_full <- ordinate(
  ps_rel_full,
  method = 'PCoA',
  distance = 'jaccard',
  binary = TRUE
)

saveRDS(
  list(bray = bray_ord_full, jaccard = jaccard_ord_full),
  'zero_handling_pcoa.rds'
)

# Table 1: partial dbRDA

partial_rda_results <- readRDS('partial_dbrda.rds')

table_1 <- partial_rda_results %>%
  transmute(
    Matrix,
    Term,
    Conditioned_on = ConditionedOn,
    Df,
    Estimate = Variance,
    F,
    p_value,
    Adj_R2
  ) %>%
  mutate(
    Matrix = factor(Matrix, levels = c('Full', 'Eukaryotes', 'Prokaryotes'))
  ) %>%
  arrange(Matrix, Term)

write.csv(table_1, 'Table_1.csv', row.names = FALSE)

# Table 2: betadisper

betadisper_results <- readRDS('betadisper.rds')

table_3 <- betadisper_results %>%
  transmute(
    Matrix = Distance,
    Term = Variable,
    F,
    p_value
  ) %>%
  mutate(
    Matrix = factor(Matrix, levels = c('Full', 'Eukaryotes', 'Prokaryotes'))
  ) %>%
  arrange(Matrix, Term)

write.csv(table_3, 'Table_2.csv', row.names = FALSE)

# Table S8: Kruskal-Wallis tests of library size

library_size_df <- readRDS('library_size.rds')

kw_test <- function(formula_lhs, formula_rhs_name) {
  kt <- kruskal.test(
    as.formula(paste(formula_lhs, '~', formula_rhs_name)),
    data = library_size_df
  )
  data.frame(
    response = formula_lhs,
    grouping = formula_rhs_name,
    chi_squared = unname(kt$statistic),
    df = unname(kt$parameter),
    p_value = kt$p.value
  )
}

kw_results <- bind_rows(
  kw_test('total_reads', 'clade'),
  kw_test('total_reads', 'habitat'),
  kw_test('total_reads', 'species'),
  kw_test('prok_frac', 'clade'),
  kw_test('prok_frac', 'habitat'),
  kw_test('prok_frac', 'species'),
  kw_test('prok_frac', 'symbiosis')
) %>%
  mutate(padj = p.adjust(p_value, method = 'BH'))

write.csv(kw_results, 'Table_S8.csv', row.names = FALSE)

# Table S13: marginal PERMANOVA

permanova_results <- readRDS('permanova.rds')

permanova_table <- permanova_results %>%
  mutate(Statistic_type = 'Marginal PERMANOVA') %>%
  relocate(Distance, Statistic_type)

write.csv(permanova_table, 'Table_S13.csv', row.names = FALSE)

# Table S14: variance partitioning

indfract_table <- readRDS('varpart_fractions.rds')

table_2 <- indfract_table %>%
  transmute(
    Matrix,
    Fraction,
    Df = as.numeric(Df),
    Adj_R2 = Adj.R.square
  ) %>%
  mutate(
    Matrix = factor(Matrix, levels = c('Full', 'Eukaryotes', 'Prokaryotes'))
  ) %>%
  arrange(Matrix, Fraction)

write.csv(table_2, 'Table_S14.csv', row.names = FALSE)

# Table S15: zero-handling sensitivity

zero_handling_sensitivity <- readRDS('zero_handling_tests.rds')

zero_permanova <- zero_handling_sensitivity$permanova %>%
  transmute(
    Matrix_Method,
    Statistic_type = 'Marginal PERMANOVA (sensitivity)',
    Term = Variable,
    Conditioned_on = NA_character_,
    Df = NA_real_,
    Variance = NA_real_,
    F,
    p_value,
    R2,
    Adj_R2 = NA_real_,
    padj
  )

zero_dbrda <- zero_handling_sensitivity$dbrda %>%
  transmute(
    Matrix_Method,
    Statistic_type = 'Partial dbRDA (sensitivity)',
    Term,
    Conditioned_on = ConditionedOn,
    Df,
    Variance,
    F,
    p_value,
    R2 = NA_real_,
    Adj_R2,
    padj = NA_real_
  )

zero_handling_table <- bind_rows(zero_permanova, zero_dbrda) %>%
  arrange(Matrix_Method, Statistic_type)

write.csv(zero_handling_table, 'Table_S15.csv', row.names = FALSE)
