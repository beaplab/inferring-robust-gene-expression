# Supplementary Figure S5: HK vs metaG normalisation.
#   A. Flavodoxin, Graff et al. 2023 clades: log2 fold change low/high iron of metaT, metaG, the metaT/metaG
#      ratio and two versions of the metaT/HK ratio (the panel A of the proposal's S7).
#   B. The HK denominator vs metaG, per clade of the metaT/HK ratio factorizations (Flavodoxin over iron,
#      Fig 2; SIT over iron and NRT2 over nitrate, Fig 7).
#
# B: one panel per gene x clade, one point per sample with metaG in the clade, coloured by the low/high category
# of the factorization's variable. Each panel carries the Spearman rho of HK GM vs metaG, its Holm-adjusted p
# (per gene) and n; panels with rho < 0.3 or p.adj >= 0.05 are dimmed (dashed fit, no CI).
#
#   HK GM  metaT-weighted geometric mean of gm_hk (the HK denominator of each unigene) over the clade's unigenes
#   metaG  sum of the MATOU metaG value of the clade's unigenes (unigenes without metaG count as 0)
#
# Input:  A: data/intermediate/supplementary/S5/graff2023_{metaT,metaG,hkratio}_counts.tsv and
#            graff2023_hkratio_pergene.tsv.gz (S5/02); data/intermediate/fig2/flavodoxin_graff2023_clade_ratios.tsv
#            (fig2/05) and flavodoxin_metaT_metaG_pergene_counts.tsv.gz (fig2/03)
#         B: data/intermediate/supplementary/S5/hk_denominator_clade_sums.tsv.gz (S5/03)
# Original: A: gene_explorer scripts/figures/flavodoxin_hk_vs_metag.R (panel A);
#           B: gene_explorer scripts/figures/hk_denominator_vs_metag.R (the scatter of
#           scripts/analysis/hk_denominator_vs_metag.qmd); the in-plot caption moved to the figure legend.
# Run time: ~1 min. Needs ggtext (coloured facet titles).
# Output: results/figures/supplementary/S5_hk_denominator_vs_metaG.{pdf,png}
#
# Usage (from the project root): /usr/bin/Rscript scripts/supplementary/S5_hk_denominator_vs_metag.R

source('R/load.R')
library(patchwork)

outfile <- 'results/figures/supplementary/S5_hk_denominator_vs_metaG'
rho_cutoff <- 0.3   # panels below this rho (or p.adj >= 0.05) are dimmed
fit_color <- '#2a78d6'
analysis_levels <- c('Flavodoxin – iron', 'SIT – iron', 'NRT2 – nitrate')

# A. Flavodoxin fold changes per Graff et al. 2023 clade (the panel A of the proposal's S7) ---------------
# log2 fold change of the median low/high iron (iron_darwin_5m, cutoff 0.5 nmol/L) of the clade sums, for
# metaT, metaG, the metaT/metaG ratio and two versions of the metaT/HK ratio (all samples and unigenes; or
# only the samples and unigenes with metaG, as the metaT/metaG ratio). Filled: Wilcoxon p.adj < 0.05 (Holm,
# per data type). Original: gene_explorer scripts/figures/flavodoxin_hk_vs_metag.R.

s7_dir <- p('intermediate', 'supplementary', 'S5')
iron <- env_variables$iron   # iron_darwin_5m, threshold 5e-4
catlevels <- c('low_iron', 'high_iron')
graff_labels <- c(clade1_dielcycle = 'Clade 1 (diel cycle)',
                  clade2_ironlimiting = 'Clade 2 (iron limiting)',
                  greenalgae_dinos = 'Green algae + dinoflagellates',
                  basal = 'Rest of the tree')
clade_labeller <- as_labeller(\(x) str_wrap(graff_labels[x], 16))

load_counts <- function(file) {
    read_tsv(file, show_col_types = FALSE) %>%
        mutate(envcat = case_when(.data[[iron$column]] < iron$threshold ~ catlevels[1],
                                  .data[[iron$column]] >= iron$threshold ~ catlevels[2]),
               envcat = factor(envcat, levels = catlevels))
}

clade_metaT <- load_counts(file.path(s7_dir, 'graff2023_metaT_counts.tsv'))
clade_metaG <- load_counts(file.path(s7_dir, 'graff2023_metaG_counts.tsv'))
clade_metagratio <- load_counts(p('intermediate', 'fig2', 'flavodoxin_graff2023_clade_ratios.tsv'))
clade_hkratio <- load_counts(file.path(s7_dir, 'graff2023_hkratio_counts.tsv'))
clade_hkratio_shared <- filter(clade_hkratio, sample %in% clade_metagratio$sample)

pergene_metag <- read_tsv(p('intermediate', 'fig2', 'flavodoxin_metaT_metaG_pergene_counts.tsv.gz'), show_col_types = FALSE) %>%
    mutate(has_metag = is.finite(count_metat / count_metag))

# HK ratio summed over the unigenes with metaG only (same unigenes and samples as the metaT/metaG ratio)
clade_hkratio_metaggenes <- read_tsv(file.path(s7_dir, 'graff2023_hkratio_pergene.tsv.gz'), show_col_types = FALSE) %>%
    semi_join(pergene_metag %>% filter(has_metag) %>% transmute(sample = str_remove(sample, 'filter$'), geneid),
              by = c('sample', 'geneid')) %>%
    group_by(sample, clade) %>%
    summarize(count_mg = sum(count), .groups = 'drop') %>%
    right_join(clade_hkratio_shared, by = c('sample', 'clade')) %>%
    mutate(count = replace_na(count_mg, 0)) %>%
    select(-count_mg)

compare_categories <- function(counts) {
    counts %>%
        filter(!is.na(envcat)) %>%
        group_by(clade) %>%
        summarize(fc = median(count[envcat == catlevels[1]]) / median(count[envcat == catlevels[2]]),
                  p = wilcox.test(count ~ envcat)$p.value,
                  .groups = 'drop') %>%
        mutate(p.adj = p.adjust(p, method = 'holm'))
}

fc_stats <- list(`metaT` = clade_metaT,
                 `metaG` = clade_metaG,
                 `metaT/metaG ratio` = clade_metagratio,
                 `metaT/HK ratio: same samples, metaG genes` = clade_hkratio_metaggenes,
                 `metaT/HK ratio: all samples, all genes` = clade_hkratio) %>%
    map(compare_categories) %>%
    bind_rows(.id = 'data') %>%
    mutate(data = fct_rev(fct_inorder(data)),
           clade = factor(clade, levels = names(graff_labels)))
print(fc_stats %>% mutate(log2fc = log2(fc)) %>% select(clade, data, log2fc, p.adj), n = Inf)

fc_plot <- fc_stats %>%
    mutate(signif = p.adj < 0.05) %>%
    ggplot(aes(log2(fc), data)) +
    geom_vline(xintercept = 0, color = 'grey60') +
    geom_segment(aes(x = 0, xend = log2(fc), yend = data), color = 'grey70') +
    geom_point(aes(shape = signif), size = 2.5, color = fit_color) +
    scale_shape_manual(values = c(`FALSE` = 1, `TRUE` = 16), labels = c(`FALSE` = 'No', `TRUE` = 'Yes'),
                       name = 'Wilcoxon p.adj < 0.05') +
    facet_wrap(~clade, nrow = 1, labeller = clade_labeller) +
    labs(x = 'log2 fold change low/high iron (> 0: higher at low iron)', y = NULL,
         title = 'Flavodoxin, clades of Graff et al. (2023)') +
    theme_phylofactorization() +
    theme(legend.position = 'bottom', plot.title = element_text(size = 10))

# B. HK denominator vs metaG per factorization clade ---------------------------------------------------

perclade <-read_tsv(p('intermediate', 'supplementary', 'S5', 'hk_denominator_clade_sums.tsv.gz'), show_col_types = FALSE) %>%
    mutate(analysis = factor(analysis, levels = analysis_levels)) %>%
    filter(metaG > 0)

# Spearman rho and Holm-adjusted p per clade (Holm across the clades of each gene) ------------------

panel_stats <- perclade %>%
    group_by(analysis, clade) %>%
    summarize(n = n(),
              rho = cor(hk_gm, metaG, method = 'spearman'),
              p = cor.test(hk_gm, metaG, method = 'spearman', exact = FALSE)$p.value, .groups = 'drop') %>%
    group_by(analysis) %>%
    mutate(p.adj = p.adjust(p, method = 'holm')) %>%
    ungroup() %>%
    mutate(signif = p.adj < 0.05 & rho >= rho_cutoff,
           label = str_c('ρ = ', sprintf('%.2f', rho), '\np.adj = ',
                         if_else(p.adj < 0.001, format(signif(p.adj, 1), scientific = TRUE), sprintf('%.3f', p.adj)),
                         '\nn = ', n))
print(panel_stats %>% select(analysis, clade, n, rho, p.adj, signif), n = Inf)

# Facets: factors first, basal last; clade name bold in the clade colours of Fig 7 -------------------

strip_colors <- clade_palette(str_c('clade_', 1:5), list())
add_strip <- function(df) {
    df %>%
        mutate(clade = fct_relevel(factor(clade), 'basal', after = Inf),
               strip = str_glue("{analysis}, <span style='color:{strip_colors[as.character(clade)]}'>**{clade}**</span>"),
               strip = fct_reorder2(strip, as.integer(analysis), as.integer(clade), \(a, c) -(min(a) * 100 + min(c))))
}

scatter_data <- perclade %>%
    left_join(select(panel_stats, analysis, clade, signif), by = c('analysis', 'clade')) %>%
    add_strip()

# Label at the top left of each panel (log axes: -Inf/Inf positions are dropped by the transform)
label_pos <- scatter_data %>%
    group_by(analysis, clade) %>%
    summarize(x = min(metaG), y = max(hk_gm) * 10^(0.3 * diff(log10(range(hk_gm)))), .groups = 'drop') %>%
    mutate(clade = as.character(clade)) %>%
    inner_join(panel_stats, by = c('analysis', 'clade')) %>%
    add_strip()

# Plot -----------------------------------------------------------------------------------------------

scatter_plot <- scatter_data %>%
    ggplot(aes(metaG, hk_gm)) +
    geom_point(aes(color = envcat, alpha = signif), size = 0.7) +
    geom_smooth(data = filter(scatter_data, signif), method = 'lm',
                color = fit_color, fill = fit_color, alpha = 0.15, linewidth = 0.6) +
    geom_smooth(data = filter(scatter_data, !signif), method = 'lm', se = FALSE,
                color = 'grey75', linewidth = 0.4, linetype = 2) +
    geom_text(data = label_pos, aes(x = x, y = y, label = label, alpha = signif),
              hjust = 0, vjust = 1, size = 2.6, lineheight = 0.9, inherit.aes = FALSE, show.legend = FALSE) +
    facet_wrap(~strip, scales = 'free', ncol = 6) +
    scale_x_log10(breaks = scales::breaks_log(n = 4), labels = scales::label_log()) +
    scale_y_log10(breaks = scales::breaks_log(n = 4), labels = scales::label_log(), expand = expansion(mult = c(0.05, 0.05))) +
    scale_color_manual(values = c(low = '#d95f02', high = '#1b9e77'), na.value = 'grey70') +
    scale_alpha_manual(values = c(`TRUE` = 0.55, `FALSE` = 0.15), guide = 'none') +
    labs(x = "Clade metaG (Σ MATOU metaG value of the gene's unigenes)",
         y = 'HK denominator (metaT-weighted geometric mean)', color = 'Category') +
    theme_phylofactorization() +
    theme(legend.position = 'bottom', strip.text = ggtext::element_markdown(size = 8)) +
    guides(color = guide_legend(override.aes = list(size = 2, alpha = 1)))

# free(): the scatter panels are not aligned to the long y labels of panel A
fig <- free(fc_plot) / scatter_plot + plot_layout(heights = c(1.5, 4)) + plot_annotation(tag_levels = 'A')

dir.create(dirname(outfile), showWarnings = FALSE, recursive = TRUE)
ggsave(str_c(outfile, '.pdf'), fig, width = 12, height = 13.5, device = cairo_pdf)   # cairo: en dash, ρ, Σ
ggsave(str_c(outfile, '.png'), fig, width = 12, height = 13.5, dpi = 200, bg = 'white')
message('Written ', outfile, '.{pdf,png}')
