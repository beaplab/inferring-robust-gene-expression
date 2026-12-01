#!/usr/bin/env perl

use warnings;
use strict;

# in order to search for modules in the directory where this script is located
use File::Basename;
use Cwd;
use lib dirname (&Cwd::abs_path(__FILE__));

# modules in this distribution
use GetOptions;
use Constants qw ($DIRECTORY_DELIMITER $DEFAULT_INPUT_FASTA_EXTENSION $FASTA_HEADER_TAXON_SEQUENCE_ID_SEPARATOR
                  $OUTPUT_TAXONOMY_EXTENSION);

# names of command line options
my $HELP_OPTION = 'help';
my $INPUT_OPTION = 'input';
my $OUTPUT_OPTION = 'output';
my $TAXONOMY_OPTION = 'taxonomy';
my $EXTENSION_OPTION = 'extension';
my $LIMIT_OPTION = 'limit';
my $TEST_OPTION = 'test';
my $FORCE_OPTION = 'force';

# types for command line options; see 'Getopt::Long' Perl documentation for information on option types
my %OPTION_TYPES = ($HELP_OPTION => '',
		    $INPUT_OPTION => '=s',
		    $OUTPUT_OPTION => '=s',
		    $TAXONOMY_OPTION => '=s',
		    $EXTENSION_OPTION => '=s',
		    $LIMIT_OPTION => '!',
		    $TEST_OPTION => '!',
		    $FORCE_OPTION => '!');

sub main 
{
    my %args = &GetOptions::get_options(\%OPTION_TYPES);

    if ($args{$HELP_OPTION} || (not ($args{$INPUT_OPTION} && $args{$OUTPUT_OPTION} && $args{$TAXONOMY_OPTION})))
    {
	&help();
	exit;
    }

    my $extension_to_use = $args{$EXTENSION_OPTION} || $DEFAULT_INPUT_FASTA_EXTENSION;

    # parse and record lineage information for each species
    my %lineages_by_species = ();
    
    open(TAXONOMY, $args{$TAXONOMY_OPTION}) || die "ERROR: could not open file '$args{$TAXONOMY_OPTION}' for read";

    while (<TAXONOMY>)
    {
	chomp;
	
	my ($species_name, $lineage) = split("\t");

	if (defined $lineages_by_species{$species_name} && $lineages_by_species{$species_name} ne $lineage)
	{
	    die "ERROR: two different lineages for the same species '$species_name': '$lineages_by_species{$species_name}' and " .
		"'$lineage'";
	}

	$lineages_by_species{$species_name} = $lineage;
    }
    
    close TAXONOMY || die "ERROR: could not close file '$args{$TAXONOMY_OPTION}' after read";

    # retrieve the species names from each FASTA file, then output a new taxonomy table including only those species
    opendir(INPUT_DIR, $args{$INPUT_OPTION}) || die "ERROR: could not open directory '$args{$INPUT_OPTION}' for read";

    my @files = readdir(INPUT_DIR);
    
    closedir INPUT_DIR || die "ERROR: could not close directory '$args{$INPUT_OPTION}' after read";

    my $files_processed = 0;
    
    # process files in sorted order (case insensitive), to make it easy to follow progress
    foreach my $file (sort { lc($a) cmp lc($b) } @files)
    {
	if ($file !~ /(.*?)\Q$extension_to_use\E$/o)
	{
	    next;
	}
	
	my $gene_name = $1;
	
	print STDOUT "--- $gene_name ---\n";
	
	my $input_fasta_file = $args{$INPUT_OPTION} . $DIRECTORY_DELIMITER . $file;
	
	my $output_taxonomy_file = $args{$OUTPUT_OPTION} . $DIRECTORY_DELIMITER . $gene_name . $OUTPUT_TAXONOMY_EXTENSION;
	
	if (-e $output_taxonomy_file && (not -z $output_taxonomy_file) && (not $args{$FORCE_OPTION}))
	{
	    print STDOUT "Skipping '$gene_name', output file '$output_taxonomy_file' already exists\n";
	    
	    next;
	}

	open(INPUT, $input_fasta_file) || die "ERROR: could not open file '$input_fasta_file' for read";

	if (not $args{$TEST_OPTION})
	{
	    open(OUTPUT, ">", $output_taxonomy_file) || die "ERROR: could not open file '$output_taxonomy_file' for write";
	}
	
	my $species_counter = 0;
	
	while (<INPUT>)
	{
	    chomp;
	    
	    if (/^>(.*)/)
	    {
		my $species_name = $1;
		
		if ($species_name =~ /(.*?)$FASTA_HEADER_TAXON_SEQUENCE_ID_SEPARATOR/o)
		{
		    $species_name = $1;
		}

		if (not defined $lineages_by_species{$species_name})
		{
		    die "ERROR: in file '$input_fasta_file', species name '$species_name' from FASTA record '$_' not " .
			"in input taxonomy";
		}

		print OUTPUT join("\t", ($species_name, $lineages_by_species{$species_name})) . "\n";
		
		$species_counter++;
	    }
	}
	
	close INPUT || die "ERROR: could not close file '$input_fasta_file' after read";

	print STDOUT "$species_counter species for output taxonomy\n";
	
	if (not $args{$TEST_OPTION})
	{
	    close OUTPUT || die "ERROR: could not close file '$output_taxonomy_file' after write";
	}

	$files_processed++;
	
	if ($args{$LIMIT_OPTION} && $files_processed == $args{$LIMIT_OPTION})
	{
	    last;
	}
    }

    print STDOUT "\n$files_processed files processed\n";
}

sub help
{
    my $HELP = <<HELP;
Syntax: $0 -$INPUT_OPTION <dir> -$OUTPUT_OPTION <dir> -$TAXONOMY_OPTION <txt> [-$EXTENSION_OPTION <ext>] [-$LIMIT_OPTION <int>] [-$TEST_OPTION] [-$FORCE_OPTION]

For each file in a directory of FASTA files, determine the species
present, retrieve their taxonomic lineages from '-$TAXONOMY_OPTION',
and print out a new taxonomy that contains only the species
represented in the FASTA file.

Species names may be delimited from sequence IDs by '$FASTA_HEADER_TAXON_SEQUENCE_ID_SEPARATOR'. If they are not,
the entire FASTA record name is considered to be the species name.

Format of '-$TAXONOMY_OPTION' file: tab-delimited, no header line, two
columns. First column is species name, second column is taxonomic
lineage (not including species name).

    -$HELP_OPTION : print this message
    -$INPUT_OPTION : input directory of FASTA files
    -$OUTPUT_OPTION : output directory of gene-specific taxonomy files
    -$TAXONOMY_OPTION : tab-delimited text file with taxonomy
    -$EXTENSION_OPTION : extension for input files (default $DEFAULT_INPUT_FASTA_EXTENSION)
    -$LIMIT_OPTION : only process this many FASTA files
    -$TEST_OPTION : do not launch commands or write files, only print what would have run
    -$FORCE_OPTION : run even if previous output files exist
   
HELP

    print STDERR $HELP;
}

&main();
