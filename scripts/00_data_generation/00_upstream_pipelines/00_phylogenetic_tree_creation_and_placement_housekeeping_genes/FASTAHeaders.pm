package FASTAHeaders;

use warnings;
use strict;

sub fasta_header_to_sequence_id
{
    my $fasta_header = shift @_;

    chomp $fasta_header;
    
    if (# Transdecoder release 2012-08-15 run on Trinity release 2012-03-17 assemblies
	$fasta_header =~ /^>(m\.\d+)\s/ ||
	# Transdecoder v5.3.0 on Trinity v2.8.2
	$fasta_header =~ /^>(TRINITY_DN\d+_c\d+_g\d+_i\d+\.p\d+)\s/ ||
	# Ancyromonas sigmoides
	$fasta_header =~ /^>(Gene\.\d+)::/ ||
	# Transdecoder v5.3.0 run on GenBank sequences
	$fasta_header =~ /^>gb\|([A-Z0-9.]+)\|\.p\d+\s/ ||
	# Aurelia sp. (Birch Aquarium, sp.1)
	$fasta_header =~ /^>Seg.*?protein_id=(Seg.*?)\|/ ||
	# Balaena mysticetus
	$fasta_header =~ /^>(bmy_\d+T\d+)/ ||
	# Transdecoder v5.3.0 run on TSA sequences
	$fasta_header =~ /^>([A-Z]+\d+\.\d+\.p\d+)/ ||
	# GenBank sequences: gi|xxx|ref| format
	$fasta_header =~ /^>gi\|\d+\|ref\|([A-Z0-9_.]+)\|\s/ ||
	# Genoscope single-cell amplified genomes
	$fasta_header =~ /^>(GS[A-Za-z0-9]+\.ASY\d+\.ANO\d+\.\d+\.\d+)\s/ ||
	# Clytia hemisphaerica
	$fasta_header =~ /^>(TCONS_\d+-protein)/ ||
	# result of search_new_species_with_BLAT.pl
	$fasta_header =~ /^>(\d+_BLAT_consensus_[A-Za-z0-9-]+)/ ||
	# GenBank protein identifier format
	$fasta_header =~ /^>([XN]P_\d+\.\d+)\s/ ||
	# Hemimastix and Spironema
	$fasta_header =~ /^>gnl\|[A-Z][a-z]+\d+\|(\d+_TR\d+_c\d+_g\d+_i\d+\.p\d+)\s/ ||
	# Ensemble Metazoa format
	$fasta_header =~ /^>(EM[A-Z]{3}P\d+)\s+pep/ ||
	# Paraphelidium tribonemae
        $fasta_header =~ /^>Partr_v1_(DN\d+_c\d+_g\d+_i\d+_m\d+)/ ||
	# Pleurobrachia bachei
	$fasta_header =~ /^>sb\|(\d+)\|/ ||
	# Augustus format
	$fasta_header =~ /^>(g\d+\.t\d+)/ ||
	# Sycon ciliatum
	$fasta_header =~ /^>(scpid\d+)\|/ ||
	# Thunnus orientalis
	$fasta_header =~ /^>superscaffold(Ba\d+_g\d+)/ ||
	# Tigriopus californicus
	$fasta_header =~ /^>(TCALIF_\d+-P[A-Z])\s/ ||
	# Tigriopus kingsejongensis
	$fasta_header =~ /^>[a-z_]+-scaffold\d+_size\d+-[a-z]+-gene-\d+\.[0-9-]+\s+protein:(Tk\d+)\s/ ||
	# Cladocopium sp. Y103 and Symbiodinium sp. Y106
	$fasta_header =~ /^>(s\d+_g\d+\.t\d+)/ ||
	# MMETSP
	$fasta_header =~ /^>(CAMPEP_\d+)\s/ ||
	# Hondaea fermentalgiana
	$fasta_header =~ /^>(GBG\d+\.\d+)\s/ ||
	# Ensembl
	$fasta_header =~ /^>(ENS[A-Z]+\d+\.\d+)\s+pep/ ||
	# Oithona nana processed with extractfeat and transeq
	$fasta_header =~ /^>(XXX_\d+_\d+_\d+)\s/ ||
	# Trepomonas sp. PC1
	$fasta_header =~ /^>(JAP\d+\.\d+)\s/ ||
	# Trichoplax sp. H2
	$fasta_header =~ /^>(RDD\d+\.\d+)\s/ ||
	# Tritrichomonas foetus
	$fasta_header =~ /^>(OH[ST]\d+\.\d+)\s/)
    {
	return $1;
    }
    else
    {
	die __PACKAGE__ . ": ERROR: could not determine gene ID for FASTA header '$fasta_header'";
    }
}

1;

