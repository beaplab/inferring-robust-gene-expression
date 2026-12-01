#!/usr/bin/env perl

use warnings;
use strict;

# in order to search for modules in the directory where this script is located
use File::Basename;
use Cwd;
use lib dirname (&Cwd::abs_path(__FILE__));

# modules in this distribution
use GetOptions;
use Table;
use Constants qw ($DIRECTORY_DELIMITER $DEFAULT_INPUT_FASTA_EXTENSION $OUTPUT_FASTA_EXTENSION
                  $FASTA_HEADER_TAXON_SEQUENCE_ID_SEPARATOR $TAXON_NAME_COLUMN $GENE_NAME_COLUMN $SEQUENCE_ID_COLUMN);

# names of command line options
my $HELP_OPTION = 'help';
my $INPUT_OPTION = 'input';
my $OUTPUT_OPTION = 'output';
my $INFO_OPTION = 'info';
my $EXTENSION_OPTION = 'extension';
my $FORCE_OPTION = 'force';
my $TEST_OPTION = 'test';

# types for command line options; see 'Getopt::Long' Perl documentation for information on option types
my %OPTION_TYPES = ($HELP_OPTION => '',
		    $INPUT_OPTION => '=s',
		    $OUTPUT_OPTION => '=s',
		    $INFO_OPTION => '=s',
		    $EXTENSION_OPTION => '=s',
		    $FORCE_OPTION => '!',
		    $TEST_OPTION => '!');

sub main 
{
    my %args = &GetOptions::get_options(\%OPTION_TYPES);

    if ($args{$HELP_OPTION} || (not ($args{$INPUT_OPTION} && $args{$OUTPUT_OPTION} && $args{$INFO_OPTION})))
    {
	&help();
	exit;
    }

    my $extension_to_use = $args{$EXTENSION_OPTION} || $DEFAULT_INPUT_FASTA_EXTENSION;
    
    # read in which taxa (or taxon/gene or taxon/sequence ID combinations) should be removed
    open(INFO, $args{$INFO_OPTION}) || die "ERROR: could not open file '$args{$INFO_OPTION}' for read";

    my $info_header = <INFO>;

    my %input_column_headers = &Table::get_column_header_indices([$TAXON_NAME_COLUMN, $GENE_NAME_COLUMN,
                                                                  $SEQUENCE_ID_COLUMN],
								 $info_header);

    my $row_count = 1;

    # the primary key for all three hashes is taxon name; the second two hashes are used to specify particular
    # gene names or sequence IDs to be removed for a taxon (with all others not removed)
    my %taxa_to_remove = ();
    my %gene_names_to_remove = ();
    my %sequence_ids_to_remove = ();

    while (<INFO>)
    {
	chomp;

	$row_count++;

	my @columns = split("\t");

	my ($taxon_name, $gene_name, $sequence_id) =
	    ($columns[$input_column_headers{$TAXON_NAME_COLUMN}],
	     $columns[$input_column_headers{$GENE_NAME_COLUMN}] || 0,
	     $columns[$input_column_headers{$SEQUENCE_ID_COLUMN}] || 0);

	if (not defined $taxon_name)
	{
	    die "ERROR: row $row_count missing taxon name";
	}

	$taxa_to_remove{$taxon_name} = 1;

	if ($gene_name)
	{
	    $gene_names_to_remove{$taxon_name}->{$gene_name} = 1;
	}

	if ($sequence_id)
	{
	    $sequence_ids_to_remove{$taxon_name}->{$sequence_id} = 1;
	}
    }

    close INFO || die "ERROR: could not close file '$args{$INFO_OPTION}' after read";

    opendir(INPUT_DIR, $args{$INPUT_OPTION}) || die "ERROR: could not open directory '$args{$INPUT_OPTION}' for read";

    my @files = readdir(INPUT_DIR);
    
    closedir INPUT_DIR || die "ERROR: could not close directory '$args{$INPUT_OPTION}' after read";

    my %total_taxa_affected = ();
    my %total_genes_affected = ();
    my $total_sequences_removed = 0;
    
    # process files in sorted order (case insensitive), to make it easy to follow progress
    foreach my $file (sort { lc($a) cmp lc($b) } @files)
    {
	if ($file =~ /(.*?)\Q$extension_to_use\E$/o)
	{
	    my $gene_name = $1;
	    
	    print STDOUT "--- $gene_name ---\n";
	    
	    my $input_file = $args{$INPUT_OPTION} . $DIRECTORY_DELIMITER . $file;
	    my $output_file = $args{$OUTPUT_OPTION} . $DIRECTORY_DELIMITER . $gene_name . $OUTPUT_FASTA_EXTENSION;

	    if (-e $output_file && (not -z $output_file) && (not $args{$FORCE_OPTION}))
	    {
		print STDOUT "Skipping '$file', output file '$output_file' already exists\n";

		next;
	    }

	    my %taxa_affected = ();
	    my $sequences_removed = 0;

	    open(INPUT, $input_file) || die "ERROR: could not open file '$input_file' for read";

	    if (not $args{$TEST_OPTION})
	    {
		open(OUTPUT, ">", $output_file) || die "ERROR: could not open file '$output_file' for write";
	    }

	    my $printing = 0;
	    
	    while (<INPUT>)
	    {
		chomp;

		if (/^>(.*)/)
		{
		    my $record_name = $1;
		    
		    if (not /$FASTA_HEADER_TAXON_SEQUENCE_ID_SEPARATOR/o)
		    {
			die "ERROR: in file '$input_file', FASTA header '$record_name' is not delimited by " .
			    "'$FASTA_HEADER_TAXON_SEQUENCE_ID_SEPARATOR'";
		    }

		    my ($taxon_name, $sequence_id) = split($FASTA_HEADER_TAXON_SEQUENCE_ID_SEPARATOR, $record_name);

		    # remove specified taxa; if there are any gene names specified for the taxon, then only remove
		    # matching gene names, and if there are any sequence IDs specified for the taxon, then only remove
		    # matching sequence IDs 
		    if (defined $taxa_to_remove{$taxon_name} &&
			((not defined $gene_names_to_remove{$taxon_name}) ||
			 defined $gene_names_to_remove{$taxon_name}->{$gene_name}) &&
			((not defined $sequence_ids_to_remove{$taxon_name}) ||
			 defined $sequence_ids_to_remove{$taxon_name}->{$sequence_id}))
		    {
			$printing = 0;

			$taxa_affected{$taxon_name} = 1;
			$sequences_removed++;

			$total_taxa_affected{$taxon_name} = 1;
			$total_genes_affected{$gene_name} = 1;
			$total_sequences_removed++;

			# to keep track of whether any taxa/gene names/sequence_ids were listed for removal but not
			# found and removed
			$taxa_to_remove{$taxon_name}++;

			if (defined $gene_names_to_remove{$taxon_name} &&
			    defined $gene_names_to_remove{$taxon_name}->{$gene_name})
			{
			    $gene_names_to_remove{$taxon_name}->{$gene_name}++;
			}
			
			if (defined $sequence_ids_to_remove{$taxon_name} &&
			    defined $sequence_ids_to_remove{$taxon_name}->{$sequence_id})
			{
			    $sequence_ids_to_remove{$taxon_name}->{$sequence_id}++;
			}
		    }
		    else
		    {
			$printing = 1;
		    }
		}

		if ($printing && (not $args{$TEST_OPTION}))
		{
		    print OUTPUT $_ . "\n";
		}
	    }

	    close INPUT || die "ERROR: could not close file '$input_file' after read";

	    if (not $args{$TEST_OPTION})
	    {
		close OUTPUT || die "ERROR: could not close file '$output_file' after write";
	    }
	    
	    print STDOUT "removed $sequences_removed sequences from " . scalar(keys %taxa_affected) . " taxa\n";
	}
    }

    print STDOUT "\ntotal removed: $total_sequences_removed sequences from " . scalar(keys %total_taxa_affected) .
	" taxa and " . scalar(keys %total_genes_affected) . " genes\n";

        
    foreach my $taxon_name (sort keys %taxa_to_remove)
    {
	if ($taxa_to_remove{$taxon_name} == 1 &&
	    (not defined $gene_names_to_remove{$taxon_name}) &&
	    (not defined $sequence_ids_to_remove{$taxon_name}))
	{
	    print STDOUT "WARNING: taxon $taxon_name specified for removal but no matching sequences were found\n";
	}
    }

    foreach my $taxon_name (sort keys %gene_names_to_remove)
    {
	foreach my $gene_name (sort keys %{$gene_names_to_remove{$taxon_name}})
	{
	    if ($gene_names_to_remove{$taxon_name}->{$gene_name} == 1)
	    {
		print STDOUT "WARNING: taxon $taxon_name gene $gene_name pair specified for removal but no matching " .
		    "sequences were found\n";
	    }
	}
    }

    foreach my $taxon_name (sort keys %gene_names_to_remove)
    {
	foreach my $sequence_id (sort keys %{$sequence_ids_to_remove{$taxon_name}})
	{
	    if ($sequence_ids_to_remove{$taxon_name}->{$sequence_id} == 1)
	    {
		print STDOUT "WARNING: taxon $taxon_name gene $sequence_id pair specified for removal but no matching " .
		    "sequences were found\n";
	    }
	}
    }
}

sub help
{
    my $HELP = <<HELP;
Syntax: $0 -$INPUT_OPTION <dir> -$OUTPUT_OPTION <dir> -$INFO_OPTION <txt> [-$EXTENSION_OPTION <ext>] [-$FORCE_OPTION] [-$TEST_OPTION]

Remove sequences from each file in a directory of FASTA files.

Required column names: $TAXON_NAME_COLUMN $GENE_NAME_COLUMN $SEQUENCE_ID_COLUMN

Input spreadsheet must contain at least a value in '$TAXON_NAME_COLUMN'. If
'$GENE_NAME_COLUMN' and\/ or '$SEQUENCE_ID_COLUMN' are also specified,
then only matching gene names (= file names) and\/ or sequence IDs
will be removed for that taxon.

NOTE: if the same taxon is listed twice, once with '$GENE_NAME_COLUMN'
and\/ or '$SEQUENCE_ID_COLUMN' specified, and once with only
'$TAXON_NAME_COLUMN' specified, then '$GENE_NAME_COLUMN' and\/ or
'$SEQUENCE_ID_COLUMN' take precedence, and only those genes/sequences
will be removed for the taxon.

    -$HELP_OPTION : print this message
    -$INPUT_OPTION : input directory
    -$OUTPUT_OPTION : output directory
    -$INFO_OPTION : input tab-delimited spreadsheet
    -$EXTENSION_OPTION : extension for input files (default $DEFAULT_INPUT_FASTA_EXTENSION)
    -$FORCE_OPTION : run even if previous output files exist
    -$TEST_OPTION : do not launch commands or write files, only print what would have run

HELP

    print STDERR $HELP;
}

&main();
