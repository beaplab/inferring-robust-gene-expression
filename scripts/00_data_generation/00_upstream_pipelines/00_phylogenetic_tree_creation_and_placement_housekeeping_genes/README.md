# Perl and R scripts associated with a pipeline to place metatranscriptomic sequences on phylogenetic trees

The rationale of the pipeline is as follows: because the analysis needs of each user may be different (different gene sets, different sets of species (potentially eukaryotes or bacteria), different input read types), and because of differences in hardware (especially batch job servers), each Perl script is designed to perform an atomic task, and no Perl script depends directly on any other (furthermore, Perl modules only contain subroutines called by more than one Perl script). Instead, results of each script are stored in the file system in standard formats, such that steps can be interchanged and/or substituted for each user's needs. This results in a larger storage footprint but will hopefully be simpler for users to adapt to their needs.

## Prepare conserved genes from [Strassert _et al_](https://doi.org/10.1038/s41467-021-22044-z).

1. Remove the following genes: tubg, rad23
1. remove_records_from_FASTAs.pl : remove non-included taxa
1. identify_chimeras_with_HMMs.pl : detect chimeric sequences for ubiquitin, tubulin, Actin, HSP70 and HSP90
1. remove_records_from_FASTAs.pl : remove chimeric sequences
1. clean_illegal_chars_from_FASTAs.pl : remove illegal characters that would prevent PREQUAL, PaPaRa or RAxML-NG from running
1. qsub.filter_sequences_with_PREQUAL.pl : run PREQUAL for accurate lengths when determining longest sequence 
1. longest_sequence_per_taxon.pl : choose longest sequence per species from PREQUAL (but output non-PREQUAL sequences) while renaming taxonomic lineages to species in FASTA headers

## For new genomes with no gene predictions, search for conserved gene orthologs

1. mask_sequences_with_SEG.pl : mask source sequences for search
1. search_species_with_BLAT.pl : search target species with BLAT and build consensus sequences

## Add orthologs from all additional species with HMMer

1. qsub.fsa.pl : align cleaned, renamed, single sequence per species Strassert et al. sequences with FSA
1. build_HMMs_from_alignments.pl : build HMMs from alignments with HMMer
1. test_parsing_FASTA_headers.pl (for additional species) : ensure unique gene names can be identified from FASTA headers
1. search_species_with_HMMs.pl : search additional species using HMMer
1. identify_chimeras_with_HMMs.pl : check whether there are chimeras in the additional sequences (if so, remove_records_from_FASTAs.pl)
1. clean_illegal_chars_from_FASTAs.pl : remove illegal characters that would prevent PREQUAL, PaPaRa or RAxML-NG from running
1. combine_FASTAs_by_gene.pl : combine sequences identified in additional species with those from Strassert et al. (single longest sequence per species, no PREQUAL)

## Build individual gene trees to identify contaminations, paralogs, etc.

1. qsub.filter_sequences_with_PREQUAL.pl
1. qsub.mafft.pl
1. trim_alignments_with_BMGE.pl
1. best_models_with_modeltest-ng.pl
1. Manually select best model among different criteria (with new column label "Evolutionary_Model")
1. qsub.raxml.pl : build individual gene trees from single gene alignments
1. compare_gene_trees_to_taxonomy.pl : use taxtastic and rppr convexify to colorize discordances between gene trees and the taxonomy (using the the 8-class YlOrRd palette from ColorBrewer v2.0, http://colorbrewer2.org)
1. remove_records_from_FASTAs.pl : remove sequences identified as contaminants, paralogs, etc.

## Prepare gene alignments/gene trees for phylogenetic placement

1. qsub.fsa.pl : align full-length sequences (after contaminants removed)
1. constraint_trees_from_taxonomy.pl : create a constraint tree for each gene based on the taxonomy and the species with sequences for the gene
1. rename_FASTA_records.pl : remove sequence IDs from sequences before running RAxML-NG
1. fasta_to_phylip.pl : convert FASTA to PHYLIP format (for later use with PaPaRa)
1. qsub.raxml.pl : run RAxML-NG with the constraint tree, to estimate branch lengths and model parameters

## Prepare reads for mapping

1. qsub.prepare_ENA_reads.pl : remove low-complexity reads using code from prinseq-lite.pl version: 0.20.4 lite (http://prinseq.sourceforge.net, Schmieder R and Edwards R: Quality control and preprocessing of metagenomic datasets. Bioinformatics 2011, 27:863-864. PMID: 21278185 DOI: 10.1093/bioinformatics/btr026)

## Map reads to genes

1. mask_sequences_with_SEG.pl : mask low complexity regions of genes for mapping
1. create_LAST_database.pl : combine all sequences into single FASTA, prepare database for mapping with lastdb (with soft masking)
1. qsub.map_reads_with_LAST.pl (calls map_reads_with_LAST.pl for each sample) : map reads to genes with LAST, keeping track of ties to downweight later; if both reads in a pair map, ensure they map to the same gene in opposite orientations, and if they overlap, merge them; use LAST parameter value -e 75 (taken from PhyloSift https://github.com/gjospin/PhyloSift)
1. count_read_mappings.pl : optional step to count read mappings for later use

## Phylogenetic placement of reads

1. qsub.gappa_chunkify.pl : deduplicate (within genes, grouped by sample) and keep track of copy numbers with gappa chunkify
1. qsub.align_reads_with_PaPaRa.pl : align each chunk to each gene using its tree from RAxML
1. qsub.epa-ng.pl : run EPA-ng on all genes/chunks to place PaPaRa-aligned reads on gene trees from RAxML
1. qsub.gappa_unchunkify.pl : merge chunks from the same sample into a single jplace file with gappa unchunkify
1. qsub.gappa_multiplicity.pl : downweight multi-mapped reads and paired ends

## Analysis of read placements using gappa

1. qsub.gappa_examine_lwr_and_edpl.pl : use two gappa examine subcommands (Likelihood Weight Ratio (LWR) and Expected Distance between Placement Locations (EDPL)) to verify the quality of placements on a gene-by-gene basis
1. taxonomy_tables_by_gene.pl : generate gene-specific taxonomy tables necessary for gappa examine assign
1. gene_summary_statistics.pl : collect information on median gene lengths, for use in calculation of fpkm-like read placement counts
