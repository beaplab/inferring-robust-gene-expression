# Supp S5, step 03: HK denominator and metaG per clade and sample, for the clades of the three metaT/HK
# ratio factorizations (Flavodoxin over iron, Fig 2; SIT over iron and NRT2 over nitrate, Fig 7).
#
# Per clade and sample (only samples with a paired metaG sample; the "uncertain" pseudo-clade dropped):
#   hk_gm  metaT-weighted geometric mean of gm_hk (the HK denominator of each unigene: geometric mean of the
#          metaT of the HK genes of its lineage in that sample) over the clade's unigenes with metaT > 0
#   metaG  sum of the MATOU metaG value of the clade's unigenes (unigenes without metaG count as 0)
#   envcat low/high category of the factorization's variable
#
# Input:  per factorization, the clade of each unigene per sample (gappa multiplicities of the per-clade
#           HK-ratio jplaces): <factorization>/clade_ratio_multiplicities (fig7/03) if present, else the
#           copy used for the paper, data/raw/placement/<gene>_hkratio_clade_multiplicities. The Flavodoxin
#           factorization of fig2/04 does not extract clades; its factor_taxa.csv is identical to GE's, so
#           the GE clades are the same.
#         pergene_hkratios.tsv.gz (gm_hk, metaT): fig7/<gene>_hk_normalisation or
#           supplementary/S5/Flavodoxin_hk_normalisation (fig7/02) if present, else
#           data/raw/placement/<gene>_hk_normalisation
#         metaT_metaG_pergene_counts (count_metag): fig2/ (Flavodoxin, fig2/03), supplementary/S9/ (S9/01)
#         metadata_factorization.tsv of each factorization (fig2/04, fig7/03)
# Output: data/intermediate/supplementary/S5/hk_denominator_clade_sums.tsv.gz
#           (analysis, sample, clade, hk_gm, metaG, envcat)
# Run time: ~1 min.
# Original: gene_explorer scripts/figures/hk_denominator_vs_metag.R (load_analysis()) and
#           scripts/analysis/hk_denominator_vs_metag.qmd
#
# Usage (from the project root):
#   Rscript scripts/00_data_generation/supplementary/S5/03_hk_denominator_clade_sums.R

source('R/load.R')

out_file <- p('intermediate', 'supplementary', 'S5', 'hk_denominator_clade_sums.tsv.gz')

first_existing <- function(...) {
    paths <- c(...)
    found <- paths[file.exists(paths)]
    if (length(found) == 0) stop('None of these exist: ', str_flatten_comma(paths))
    found[1]
}

analyses <- tribble(
    ~gene,        ~variable, ~catcol,      ~factorization_dir,                                        ~hk_dir,                                                          ~metag_file,
    'Flavodoxin', 'iron',    'ironcat',    p('intermediate', 'fig2', 'flavodoxin_hkratio_factorization'), p('intermediate', 'supplementary', 'S5', 'Flavodoxin_hk_normalisation'), p('intermediate', 'fig2', 'flavodoxin_metaT_metaG_pergene_counts.tsv.gz'),
    'SIT',        'iron',    'ironcat',    p('intermediate', 'fig7', 'SIT_iron_hkratio_factorization'),   p('intermediate', 'fig7', 'SIT_hk_normalisation'),                  p('intermediate', 'supplementary', 'S9', 'SIT_metaT_metaG_pergene_counts.tsv.gz'),
    'NRT2',       'nitrate', 'nitratecat', p('intermediate', 'fig7', 'NRT2_nitrate_hkratio_factorization'), p('intermediate', 'fig7', 'NRT2_hk_normalisation'),                p('intermediate', 'supplementary', 'S9', 'NRT2_metaT_metaG_pergene_counts.tsv.gz')) %>%
    mutate(analysis = str_c(gene, ' – ', variable))

load_analysis <- function(gene, variable, catcol, factorization_dir, hk_dir, metag_file, analysis) {
    mult_dir <- first_existing(file.path(factorization_dir, 'clade_ratio_multiplicities'),
                               p('placement', str_c(gene, '_hkratio_clade_multiplicities')))
    hk_file <- first_existing(file.path(hk_dir, 'pergene_hkratios.tsv.gz'),
                              p('placement', str_c(gene, '_hk_normalisation'), 'pergene_hkratios.tsv.gz'))
    message(analysis, ': clades from ', mult_dir, '; HK from ', hk_file)

    clades <- tibble(path = list.files(mult_dir, full.names = TRUE)) %>%
        mutate(data = map(path, ~read_tsv(.x, col_names = c('sample_clade', 'geneid', 'hkratio'), col_types = 'ccd'))) %>%
        unnest(data) %>%
        transmute(sample = str_c(str_remove(sample_clade, 'filter.*'), 'filter'),
                  clade = str_extract(sample_clade, 'filter(.*)', group = 1), geneid) %>%
        filter(clade != 'uncertain')

    hk <- read_tsv(hk_file, show_col_types = FALSE) %>%
        select(sample = jplace_sample, geneid = name, metaT, gm_hk)

    metag <- read_tsv(metag_file, show_col_types = FALSE) %>%
        select(sample, geneid, count_metag)

    category <- read_tsv(file.path(factorization_dir, 'metadata_factorization.tsv'), show_col_types = FALSE) %>%
        transmute(sample = `Sample Code`, envcat = str_remove(.data[[catcol]], str_c('_', variable)))

    clades %>%
        filter(sample %in% metag$sample) %>%          # samples with metaG only
        inner_join(hk, by = c('sample', 'geneid')) %>%
        left_join(metag, by = c('sample', 'geneid')) %>%
        mutate(count_metag = replace_na(count_metag, 0)) %>%
        filter(metaT > 0) %>%
        group_by(sample, clade) %>%
        summarize(hk_gm = exp(weighted.mean(log(gm_hk), metaT)),
                  metaG = sum(count_metag), .groups = 'drop') %>%
        left_join(category, by = 'sample') %>%
        mutate(analysis = analysis, .before = 1)
}

perclade <- pmap_dfr(analyses, load_analysis)
dir.create(dirname(out_file), showWarnings = FALSE, recursive = TRUE)
write_tsv(perclade, out_file)
message('Written ', out_file, ': ', nrow(perclade), ' rows (', sum(perclade$metaG > 0), ' with metaG)')
