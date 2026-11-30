# Workflow (workflows/florenciella_parvula.qmd): genes of Florenciella parvula differentially expressed
# between low and high iron Tara samples, with fastEmu (radEmu with a reference set of genes).
#
# 1. Samples: those of Fig 3 panel E with >= 1000 expressed F. parvula genes, restricted to Tara Carradec
#    2012, with iron in the env table
# 2. Iron category: Darwin model iron at 5 m, high_iron if > 5e-04, low_iron otherwise
# 3. Genes: the Fig 3 panel D classification. 'To be removed' genes (large crossmapping with Pelagomonas)
#    are dropped; genus-level genes are neither tested nor used as reference (they collect reads of every
#    Florenciella species, so they track the genus, not F. parvula)
# 4. Input is RAW READ COUNTS (Numreads), not TPM: F. parvula TPMs are tiny (median nonzero ~0.065), so
#    fastEmu's count model only sees the zero pattern and the robust step fails to converge
# 5. Reference set: housekeeping genes detected in >= 50% of samples (all HK genes give a denominator that
#    is ~78% zeros); tested genes: > 10 reads in total and detected in >= 25% of samples, plus every
#    Ferredoxin / Flavodoxin
# 6. fastEmu fit, then the robust score test for the genes whose interval excludes 0 and |estimate| >= 0.4,
#    in parallel chunks reusing the fitted B
#
# Input:  data/intermediate/fig3/allstatistics_florenciella_plus_other.tsv.gz
#         data/intermediate/fig3/crossmapping_florenciella_against_all_transcriptomes.tsv.gz
#         data/raw/quantification/alignment/Numreads_EP00618_Florenciella_parvula_quant-over_2012_carradec_tara.tsv
#         data/raw/env/tara_env.tsv.gz
#         data/raw/genomic/functional_annotation/EP00618_Florenciella_parvula.emapper.annotations
#         data/raw/gene_data/linkage_eggnogdb/correspondence_annotations.tsv
# Output: data/intermediate/workflows/florenciella_de/
#           fastemu_categorical_florenciella.rds                 first fit (~2.3 GB, not kept in the project)
#           fastemu_categorical_robust_florenciella.rds          robust test (coef + B)
#           fastemu_categorical_robust_coeffs_florenciella.tsv   its coefficients (read by the workflow)
# Run time: hours; the robust test runs n_cores workers of ~7 GB each. Needs fastEmu and radEmu.
# Original: delving_into_florenciella src/analysis/differential_expression_florenciella.R. The outputs in
#           data/intermediate/workflows/florenciella_de/ were copied from that run (not rerun here); the
#           original read the older env table envdata_Tara_All_downloaded_metaT_nisaba.tsv.
#
# Usage: /usr/bin/Rscript scripts/00_data_generation/workflows/01_florenciella_fastemu_iron.R [--prepare-only]
#   --prepare-only  stop after building the count matrix (prints its size; no fit)

source('R/load.R')
# fastEmu / radEmu are called with :: (attaching them masks dplyr::select)

prepare_only <- '--prepare-only' %in% commandArgs(trailingOnly = TRUE)
out_dir <- p('intermediate', 'workflows', 'florenciella_de')
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

hk_min_prevalence <- 0.5
gene_min_prevalence <- 0.25

# Sample selection (Fig 3 panel E) -------------------------------------------

selected_samples <- read_tsv(p('intermediate', 'fig3', 'allstatistics_florenciella_plus_other.tsv.gz'),
                             show_col_types = FALSE) %>%
    filter(taxon == 'EP00618_Florenciella_parvula',
           dataset == '2012_carradec_tara',
           occurrence_genes >= 1000) %>%
    pull(sample)

florenciella <- read_tsv(p('quant_alignment', 'Numreads_EP00618_Florenciella_parvula_quant-over_2012_carradec_tara.tsv'),
                         show_col_types = FALSE) %>%
    filter(sample %in% selected_samples)
message('Selected samples: ', nrow(florenciella))

# Gene classification (Fig 3 panel D) ------------------------------------------

gene_flags <- read_tsv(p('intermediate', 'fig3', 'crossmapping_florenciella_against_all_transcriptomes.tsv.gz'),
                       show_col_types = FALSE) %>%
    mutate(category_cross = ifelse(category_cross == 'only reads crossmapped!',
                                   'large crossmapping (>50%)', category_cross)) %>%
    select(comparison, gene_name, category_cross) %>%
    distinct(.keep_all = TRUE) %>%
    pivot_wider(names_from = comparison, values_from = category_cross, id_cols = gene_name) %>%
    mutate(classification = case_when(
        Pelagomonas == 'large crossmapping (>50%)' ~ 'To be removed',
        RCC1587 == 'large crossmapping (>50%)' &
            RCC1693 == 'large crossmapping (>50%)' &
            RCC1007 == 'large crossmapping (>50%)' ~ 'Established at genus level',
        RCC1587 == 'large crossmapping (>50%)' ~ 'Crossmapping with sister species',
        TRUE ~ 'Specific to species level'))

genes_removed <- gene_flags$gene_name[gene_flags$classification == 'To be removed']
genes_genus <- gene_flags$gene_name[gene_flags$classification == 'Established at genus level']

florenciella <- select(florenciella, -any_of(genes_removed))

# Environmental data -------------------------------------------------------------

env.df <- read_tara_env() %>%
    filter(name_downloaded %in% florenciella$sample) %>%
    distinct(name_downloaded, .keep_all = TRUE) %>%
    filter(!is.na(iron_darwin_5m)) %>%
    mutate(iron_darwin_5m = ifelse(iron_darwin_5m > 5e-04, 'high_iron', 'low_iron')) %>%
    select(name_downloaded, iron_darwin_5m)

florenciella <- filter(florenciella, sample %in% env.df$name_downloaded)
message('Samples with environmental data: ', nrow(florenciella))
print(count(env.df, iron_darwin_5m))

# Annotation and housekeeping genes --------------------------------------------------
# HK genes: annotation rows with a `houseg` match (as in the original; housekeeping_ids() uses `label`,
# which misses 8 HK names)

annotation <- read_annotation_housekeeping(p('annotation', 'EP00618_Florenciella_parvula.emapper.annotations')) %>%
    rename(gene_name = `#query`)

counts <- florenciella %>% column_to_rownames('sample') %>% as.matrix()
prevalence <- colMeans(counts > 0)

allhousekeeping <- annotation %>% filter(!is.na(houseg)) %>% pull(gene_name) %>% intersect(colnames(counts))
reference_hk <- allhousekeeping[prevalence[allhousekeeping] >= hk_min_prevalence] %>% setdiff(genes_genus)

ferredoxins_and_flavodoxins <- annotation %>%
    filter(str_detect(Description, '^Ferredoxin$|^Flavodoxin$')) %>%
    pull(gene_name) %>%
    intersect(colnames(counts)) %>%
    setdiff(genes_genus)

# Gene selection -----------------------------------------------------------------------

selgenes <- names(which(colSums(counts) > 10 & prevalence >= gene_min_prevalence)) %>% setdiff(genes_genus)

Y <- counts[, unique(c(selgenes, reference_hk, ferredoxins_and_flavodoxins))]
Y <- Y[rowSums(Y) != 0, colSums(Y) != 0]

envcategoric <- env.df %>% column_to_rownames('name_downloaded') %>% .[rownames(Y), , drop = FALSE]
reference_set <- intersect(reference_hk, colnames(Y))

message('Y: ', nrow(Y), ' samples x ', ncol(Y), ' genes | housekeeping reference genes: ',
        length(reference_set), ' (of ', length(allhousekeeping), ' housekeeping genes)')

if (prepare_only) quit(save = 'no')

# fastEmu ----------------------------------------------------------------------------

categorical_iron <- fastEmu::fastEmuFit(reference_set = reference_set, formula = ~iron_darwin_5m,
                               data = envcategoric, Y = Y, run_score_tests = FALSE, verbose = TRUE)
write_rds(categorical_iron, file.path(out_dir, 'fastemu_categorical_florenciella.rds'))

## Robust test -------------------------------------------------------------------------
# Each score test is independent: the genes are split into chunks run in parallel, and the workers
# return only the tested rows (the full fit object is too large to send back). ~7 GB per worker.

taxa_names <- as_tibble(categorical_iron$coef) %>%
    filter(lower > 0 | upper < 0, abs(estimate) >= 0.4) %>%
    pull(category)
taxa_to_test <- which(colnames(Y) %in% taxa_names)
message('Genes passed to the robust test: ', length(taxa_to_test))

n_cores <- 6
chunks <- split(taxa_to_test, cut(seq_along(taxa_to_test), n_cores * 3, labels = FALSE))
B_first <- categorical_iron$B
coef_first <- as_tibble(categorical_iron$coef)
rm(categorical_iron); invisible(gc())

robust_chunks <- parallel::mclapply(chunks, function(js) {
    fit <- fastEmu::fastEmuFit(formula = ~iron_darwin_5m, data = envcategoric, Y = Y,
                      reference_set = reference_set, B = B_first,
                      test_kj = data.frame(k = 2, j = js), verbose = FALSE)
    out <- as_tibble(fit$coef) %>% filter(!is.na(pval)) %>% select(category, score_stat, pval)
    rm(fit); invisible(gc())
    out
}, mc.cores = n_cores, mc.preschedule = FALSE)

failed <- map_lgl(robust_chunks, ~ !is_tibble(.x))
if (any(failed)) stop('Robust test failed in ', sum(failed), ' chunk(s)')

categorical_robust <- list(
    coef = coef_first %>%
        select(-any_of(c('score_stat', 'pval'))) %>%
        left_join(bind_rows(robust_chunks), by = 'category'),
    B = B_first)

write_rds(categorical_robust, file.path(out_dir, 'fastemu_categorical_robust_florenciella.rds'))
write_tsv(categorical_robust$coef %>%
              mutate(reference_gene = category %in% reference_set, prevalence = prevalence[category]),
          file.path(out_dir, 'fastemu_categorical_robust_coeffs_florenciella.tsv'))
