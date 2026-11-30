# Fig 5: placement uncertainty of the MATOU metaT unigenes on the reference tree of every housekeeping
# (HK) gene and SIT, NRT2 and Flavodoxin, as the Expected Distance between Placement Locations (EDPL).
#
# EDPL of a pquery: sum over pairs of its candidate placements of LWR_i x LWR_j x the tree distance
# between the two edges (gappa examine edpl). 0 when all the weight is on one edge; large when the weight
# is spread over distant parts of the tree. Unlike the LWR of the best placement, it does not saturate
# at 1 and it says how far apart the alternative placements are.
#
# EDPL is in branch-length units (substitutions per site), and the scale of the reference trees varies
# between genes, so it is also given relative to the median pairwise tip-to-tip distance of the tree
# (edpl_norm_*): 0.1 = the alternative placements are, on average, a tenth of a typical tip-to-tip
# distance apart.
#
# Per gene (all samples together, metazoan placements already removed):
#   edpl_median, edpl_mean, edpl_weighted_median (weighted by multiplicity), frac_edpl_zero,
#   median_tip_distance, edpl_norm_median, edpl_norm_weighted_median, edpl_norm_mean
#   The mean is the one plotted in Fig 5A: in 68 genes more than half of the pqueries have all their weight
#   on one edge, so their median EDPL is 0 (the same genes whose median LWR is 1).
#   histogram of the normalized EDPL (bins of 0.02 up to 1; the last bin holds everything >= 1)
#
# Input:  data/raw/placement/hk_matou_jplaces/<gene>/<sample>filter_basal_branches.jplace.gz (15 GB)
# Output: data/intermediate/fig5/edpl_cache/<gene>.rds        one per gene (a rerun only does the missing
#                                                              genes)
#         data/intermediate/fig5/edpl_summary.tsv             one row per gene
#         data/intermediate/fig5/edpl_distribution.tsv.gz     histogram of the normalized EDPL per gene
#         The two tables are only written once every gene has its cache file.
# Run time: ~1 h with 4 cores. Needs gappa (examine edpl; tested with v0.9.0).
#
# Usage (from the project root):
#   /usr/bin/Rscript scripts/00_data_generation/fig5/02_edpl.R [gene ...]   (default: all genes)

source('R/load.R')
library(parallel)

jplace_dir <- p('placement', 'hk_matou_jplaces')
out_dir <- p('intermediate', 'fig5')
cache_dir <- file.path(out_dir, 'edpl_cache')
dir.create(cache_dir, showWarnings = FALSE, recursive = TRUE)

edpl_breaks <- round(seq(0, 1, by = 0.02), 2)

# FAD1 is in the jplace folder but is neither a HK gene nor in the paper
all_genes <- setdiff(list.files(jplace_dir), 'FAD1')
genes <- commandArgs(trailingOnly = TRUE)
if (length(genes) == 0) genes <- all_genes

weighted_median <- function(x, w) {
    o <- order(x)
    x[o][which(cumsum(w[o]) >= sum(w) / 2)[1]]
}

# Median pairwise tip-to-tip distance of the reference tree stored in a jplace
median_tip_distance <- function(jplace) {
    tree <- ape::read.tree(text = str_remove_all(read_jplace(jplace)$tree, '\\{\\d+\\}'))
    d <- ape::cophenetic.phylo(tree)
    median(d[upper.tri(d)])
}

# EDPL of every pquery of one gene, all samples in one gappa run
gene_edpl <- function(gene) {
    cache_file <- file.path(cache_dir, str_c(gene, '.rds'))
    if (file.exists(cache_file)) return(readRDS(cache_file))

    gene_dir <- file.path(jplace_dir, gene)
    tmp <- tempfile(str_c('edpl_', gene, '_'))
    dir.create(tmp)
    on.exit(unlink(tmp, recursive = TRUE))
    status <- system2('gappa', c('examine', 'edpl', '--jplace-path', gene_dir, '--out-dir', tmp,
                                 '--threads', '1', '--allow-file-overwriting'),
                      stdout = file.path(tmp, 'gappa.log'), stderr = file.path(tmp, 'gappa.log'))
    if (status != 0) stop('gappa examine edpl failed for ', gene, ':\n',
                          str_c(readLines(file.path(tmp, 'gappa.log')), collapse = '\n'))
    edpl <- read_csv(file.path(tmp, 'edpl_list.csv'), col_types = 'ccdd',
                     col_select = c(Multiplicity, EDPL))

    tip_dist <- median_tip_distance(list.files(gene_dir, pattern = 'jplace.gz$', full.names = TRUE)[1])
    edpl <- mutate(edpl, edpl_norm = EDPL / tip_dist)

    summary <- edpl %>%
        summarize(n_pqueries = n(),
                  edpl_median = median(EDPL),
                  edpl_mean = mean(EDPL),
                  edpl_weighted_median = weighted_median(EDPL, Multiplicity),
                  frac_edpl_zero = mean(EDPL == 0)) %>%
        mutate(median_tip_distance = tip_dist,
               edpl_norm_median = edpl_median / tip_dist,
               edpl_norm_weighted_median = edpl_weighted_median / tip_dist,
               houseg = gene, .before = 1)

    hist <- edpl %>%
        mutate(bin_start = edpl_breaks[findInterval(pmin(edpl_norm, 1), edpl_breaks)],
               # values >= 1 go to the last bin
               bin_start = pmin(bin_start, max(head(edpl_breaks, -1)))) %>%
        group_by(bin_start) %>%
        summarize(count = n(), weighted_mass = sum(Multiplicity)) %>%
        right_join(tibble(bin_start = head(edpl_breaks, -1)), by = 'bin_start') %>%
        replace_na(list(count = 0, weighted_mass = 0)) %>%
        arrange(bin_start) %>%
        mutate(frac = count / sum(count),
               weighted_frac = weighted_mass / sum(weighted_mass),
               houseg = gene, .before = 1)

    res <- list(summary = summary, hist = hist)
    saveRDS(res, cache_file)
    res
}

done <- mclapply(genes, function(g) try(gene_edpl(g)), mc.cores = 4, mc.preschedule = FALSE)
failed <- genes[map_lgl(done, ~inherits(.x, 'try-error'))]
if (length(failed) > 0) warning('Failed genes: ', str_c(failed, collapse = ', '))

# Summary tables, only with every gene done ---------------------------------------------------------------
missing <- all_genes[!file.exists(file.path(cache_dir, str_c(all_genes, '.rds')))]
if (length(missing) > 0) {
    message(length(missing), ' genes without EDPL yet; summary tables not written')
    quit(save = 'no')
}

results <- map(file.path(cache_dir, str_c(all_genes, '.rds')), readRDS)
map_dfr(results, 'summary') %>%
    mutate(edpl_norm_mean = edpl_mean / median_tip_distance) %>%
    relocate(houseg) %>%
    write_tsv(file.path(out_dir, 'edpl_summary.tsv'))
write_tsv(map_dfr(results, 'hist'), file.path(out_dir, 'edpl_distribution.tsv.gz'))
