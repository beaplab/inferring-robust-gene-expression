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
use Constants qw ($DIRECTORY_DELIMITER $DEFAULT_INPUT_FASTA_EXTENSION $OUTPUT_FASTA_EXTENSION $TAXON_NAME_COLUMN $NEW_NAME_COLUMN
                  $FASTA_HEADER_TAXON_SEQUENCE_ID_SEPARATOR $SEQUENCE_ID_COLUMN);

# names of command line options
my $HELP_OPTION = 'help';
my $INPUT_OPTION = 'input';
my $OUTPUT_OPTION = 'output';
my $RENAME_OPTION = 'rename';
my $EXTENSION_OPTION = 'extension';
my $FORCE_OPTION = 'force';
my $TEST_OPTION = 'test';

# types for command line options; see 'Getopt::Long' Perl documentation for information on option types
my %OPTION_TYPES = ($HELP_OPTION => '',
		    $INPUT_OPTION => '=s',
		    $OUTPUT_OPTION => '=s',
		    $RENAME_OPTION => '=s',
		    $EXTENSION_OPTION => '=s',
		    $FORCE_OPTION => '!',
		    $TEST_OPTION => '!');

sub main 
{
    my %args = &GetOptions::get_options(\%OPTION_TYPES);

    if ($args{$HELP_OPTION} || (not ($args{$INPUT_OPTION} && $args{$OUTPUT_OPTION} && $args{$RENAME_OPTION})))
    {
	&help();
	exit;
    }

    my $extension_to_use = $args{$EXTENSION_OPTION} || $DEFAULT_INPUT_FASTA_EXTENSION;
    
    my %new_taxon_names = ();
	
    # read in renaming spreadsheet
    if ($args{$RENAME_OPTION} ne $SEQUENCE_ID_COLUMN)
    {
	open(RENAME, $args{$RENAME_OPTION}) || die "ERROR: could not open file '$args{$RENAME_OPTION}' for read";
	
	my $rename_header = <RENAME>;
	
	my %input_column_headers = &Table::get_column_header_indices([$TAXON_NAME_COLUMN, $NEW_NAME_COLUMN],
								     $rename_header);
	
	my $row_count = 1;
	
	while (<RENAME>)
	{
	    chomp;
	    
	    $row_count++;
	    
	    my @columns = split("\t");
	    
	    my ($old_taxon_name, $new_taxon_name) = ($columns[$input_column_headers{$TAXON_NAME_COLUMN}],
						     $columns[$input_column_headers{$NEW_NAME_COLUMN}]);
	    
	    if (not (defined $old_taxon_name && defined $new_taxon_name))
	    {
		die "ERROR: row $row_count missing old taxon name or new taxon name";
	    }
	    
	    $new_taxon_names{$old_taxon_name} = $new_taxon_name;
	}
	
	close RENAME || die "ERROR: could not close file '$args{$RENAME_OPTION}' after read";
    }

    # for each input file, rename species as appropriate for each FASTA header
    opendir(INPUT_DIR, $args{$INPUT_OPTION}) || die "ERROR: could not open directory '$args{$INPUT_OPTION}' for read";

    my @files = readdir(INPUT_DIR);
    
    closedir INPUT_DIR || die "ERROR: could not close directory '$args{$INPUT_OPTION}' after read";

    my %total_taxa_affected = ();
    my %total_genes_affected = ();
    my $total_sequences_renamed = 0;
    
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
	    my $sequences_renamed = 0;
	    
	    open(INPUT, $input_file) || die "ERROR: could not open file '$input_file' for read";

	    if (not $args{$TEST_OPTION})
	    {
		open(OUTPUT, ">", $output_file) || die "ERROR: could not open file '$output_file' for write";
	    }

	    while (<INPUT>)
	    {
		chomp;

		if (/^>(.*)/)
		{
		    my $record_name = $1;
		    
		    if ($record_name !~ /$FASTA_HEADER_TAXON_SEQUENCE_ID_SEPARATOR/o)
		    {
			die "ERROR: in file '$input_file', FASTA header '$record_name' is not delimited by " .
			    "'$FASTA_HEADER_TAXON_SEQUENCE_ID_SEPARATOR'";
		    }

		    my ($taxon_name, $sequence_id) = split($FASTA_HEADER_TAXON_SEQUENCE_ID_SEPARATOR, $record_name);

		    if (defined $new_taxon_names{$taxon_name} || $args{$RENAME_OPTION} eq $SEQUENCE_ID_COLUMN)
		    {
			if ($args{$RENAME_OPTION} ne $SEQUENCE_ID_COLUMN)
			{
			    $taxon_name = $new_taxon_names{$taxon_name};
			}

			$sequences_renamed++;
			$total_sequences_renamed++;

			$taxa_affected{$taxon_name} = 1;
			
			$total_taxa_affected{$taxon_name} = 1;
			$total_genes_affected{$gene_name} = 1;
		    }
		    
		    if (not $args{$TEST_OPTION})
		    {
			if ($args{$RENAME_OPTION} ne $SEQUENCE_ID_COLUMN)
			{
			    print OUTPUT ">" . $taxon_name . $FASTA_HEADER_TAXON_SEQUENCE_ID_SEPARATOR . $sequence_id . "\n";
			}
			else
			{
			    print OUTPUT ">" . $taxon_name . "\n";
			}
		    }
		}
		elsif (not $args{$TEST_OPTION})
		{
		    print OUTPUT $_ . "\n";
		}
	    }

	    close INPUT || die "ERROR: could not close file '$input_file' after read";

	    if (not $args{$TEST_OPTION})
	    {
		close OUTPUT || die "ERROR: could not close file '$output_file' after write";
	    }
	    
	    print STDOUT "renamed $sequences_renamed sequences from " . scalar(keys %taxa_affected) . " taxa\n";
	}
    }

    print STDOUT "\ntotal renamed: $total_sequences_renamed sequences from " . scalar(keys %total_taxa_affected) .
	" taxa and " . scalar(keys %total_genes_affected) . " genes\n";
}

sub help
{
    my $HELP = <<HELP;
Syntax: $0 -$INPUT_OPTION <dir> -$OUTPUT_OPTION <dir> -$RENAME_OPTION (<txt> or $SEQUENCE_ID_COLUMN) [-$EXTENSION_OPTION <ext>] [-$FORCE_OPTION] [-$TEST_OPTION]

For each file in a directory of FASTA files, create an output file
with the specified taxa renamed.

Taxon names must be delimited from sequence IDs by '$FASTA_HEADER_TAXON_SEQUENCE_ID_SEPARATOR'.

Columns in tab-delimited spreadsheet '-$RENAME_OPTION':
Name in input files: $TAXON_NAME_COLUMN
New name in output files: $NEW_NAME_COLUMN

    -$HELP_OPTION : print this message
    -$INPUT_OPTION : input directory
    -$OUTPUT_OPTION : output directory
    -$RENAME_OPTION : list of taxa to rename; if the keyword '$SEQUENCE_ID_COLUMN' is specified,
              instead of renaming taxa, remove all sequence IDs from the file
    -$EXTENSION_OPTION : extension for input files (default $DEFAULT_INPUT_FASTA_EXTENSION)
    -$FORCE_OPTION : run even if previous output files exist
    -$TEST_OPTION : do not launch commands or write files, only print what would have run

HELP

    print STDERR $HELP;
}

&main();
