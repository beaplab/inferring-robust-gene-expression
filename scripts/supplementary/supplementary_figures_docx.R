# Word document with every supplementary figure (S1-S9) and its caption, one figure per page.
#
# Captions come from the "## Captions" section of scripts/supplementary/README.md (the working notes
# "*Open:*" and "*Fill-in for the text:*" are left out). Figures are the PNGs in
# results/figures/supplementary/ (S8 has two: S8a and S8b), so run the figure scripts first.
#
# Output: results/supplementary_information/supplementary_figures.docx
# Needs pandoc (2.9 tested). Run time: seconds.
#
# Usage (from the project root): /usr/bin/Rscript scripts/supplementary/supplementary_figures_docx.R

source('R/load.R')

readme <- 'scripts/supplementary/README.md'
fig_dir <- 'results/figures/supplementary'
outfile <- 'results/supplementary_information/supplementary_figures.docx'
max_width <- 6.3    # inches (page text width with pandoc's default margins)
page_height <- 8.8  # inches of text height available for images + caption (Letter, 1-inch margins)
max_height <- 6.0   # inches, cap for a single image
min_height <- 4.5   # inches: a long caption (S5) continues on the next page rather than shrink the figure

# Captions -------------------------------------------------------------------------------------------

lines <- read_lines(readme)
lines <- lines[(which(lines == '## Captions') + 1):length(lines)]
starts <- str_which(lines, '^\\*\\*Supplementary Figure S\\d\\.\\*\\*')
ends <- c(starts[-1] - 1, length(lines))
ends[length(ends)] <- str_which(lines, '^\\*\\*Supplementary Table')[1] - 1

captions <- map2(starts, ends, \(s, e) {
    block <- lines[s:e]
    # drop the working notes (a paragraph starting with *Open:* or *Fill-in ...:*) and what follows them
    note <- str_which(block, '^\\*(Open|Fill-in)')
    if (length(note) > 0) block <- block[seq_len(note[1] - 1)]
    # pandoc needs a blank line between the title paragraph and the first bullet
    first_bullet <- str_which(block, '^- ')[1]
    if (!is.na(first_bullet)) block <- append(block, '', after = first_bullet - 1)
    str_trim(str_flatten(block, '\n'), side = 'right')
})
names(captions) <- str_match(lines[starts], 'Figure (S\\d)')[, 2]

# Figures --------------------------------------------------------------------------------------------

# Height left for the images once the caption is on the page: ~80 characters per line of 11-pt text,
# ~0.19 in per line, plus a little per paragraph/bullet
caption_height <- function(caption) {
    paragraphs <- str_split(caption, '\\n(?=\\s*- |\\s*$)')[[1]]
    sum(ceiling(nchar(paragraphs) / 80)) * 0.19 + length(paragraphs) * 0.1
}

image_md <- function(png_file, height_budget, n_images = 1) {
    dims <- dim(png::readPNG(png_file, info = TRUE))   # height, width (pixels)
    width <- max_width
    height <- width * dims[1] / dims[2]
    limit <- min(max_height, max(min_height / n_images, height_budget))
    size <- if (height > limit) sprintf('height=%.2fin', limit) else sprintf('width=%.2fin', width)
    str_glue('![]({normalizePath(png_file)}){{{size}}}')
}

page_break <- '```{=openxml}\n<w:p><w:r><w:br w:type="page"/></w:r></w:p>\n```'

sections <- imap_chr(captions, \(caption, fig) {
    pngs <- sort(list.files(fig_dir, pattern = str_c('^', fig, '[a-z]?_.*\\.png$'), full.names = TRUE))
    if (length(pngs) == 0) stop('No PNG for ', fig, ' in ', fig_dir)
    budget <- (page_height - caption_height(caption)) / length(pngs) - 0.15
    str_flatten(c(map_chr(pngs, image_md, height_budget = budget, n_images = length(pngs)), caption), '\n\n')
})

md <- str_flatten(c('---\ntitle: "Supplementary Figures"\n---', sections), str_c('\n\n', page_break, '\n\n'))

# The title block is followed by the first figure on the same page
md <- str_replace(md, fixed(str_c('---\n\n', page_break)), '---')

md_file <- tempfile(fileext = '.md')
write_lines(md, md_file)
dir.create(dirname(outfile), showWarnings = FALSE, recursive = TRUE)
status <- system2('pandoc', c(md_file, '-f', 'markdown', '-o', outfile))
stopifnot(status == 0)
message('Written ', outfile, ' (', length(captions), ' figures: ', str_flatten_comma(names(captions)), ')')
