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
                  $FASTA_HEADER_TAXON_SEQUENCE_ID_SEPARATOR $PREQUAL_OUTPUT_EXTENSION);

# names of command line options
my $HELP_OPTION = 'help';
my $INPUT_OPTION = 'input';
my $OUTPUT_OPTION = 'output';
my $LENGTHS_OPTION = 'lengths';
my $RENAME_OPTION = 'rename';
my $EXTENSION_OPTION = 'extension';
my $EXTLENGTHS_OPTION = 'extlengths';
my $FORCE_OPTION = 'force';
my $TEST_OPTION = 'test';

# types for command line options; see 'Getopt::Long' Perl documentation for information on option types
my %OPTION_TYPES = ($HELP_OPTION => '',
		    $INPUT_OPTION => '=s',
		    $OUTPUT_OPTION => '=s',
		    $LENGTHS_OPTION => '=s',
		    $RENAME_OPTION => '=s',
		    $EXTENSION_OPTION => '=s',
		    $EXTLENGTHS_OPTION => '=s',
		    $FORCE_OPTION => '!',
		    $TEST_OPTION => '!');

sub main 
{
    my %args = &GetOptions::get_options(\%OPTION_TYPES);

    if ($args{$HELP_OPTION} || (not ($args{$INPUT_OPTION} && $args{$OUTPUT_OPTION})))
    {
	&help();
	exit;
    }

    my $extension_to_use = $args{$EXTENSION_OPTION} || $DEFAULT_INPUT_FASTA_EXTENSION;
    my $lengths_extension_to_use = $extension_to_use;

    if ($args{$LENGTHS_OPTION})
    {
	$lengths_extension_to_use = $args{$EXTLENGTHS_OPTION} || $PREQUAL_OUTPUT_EXTENSION;
    }
    
    # the primary key for all three hashes is taxon name; the second two hashes are used to specify particular
    # gene names or sequence IDs to be removed for a taxon (with all others not removed)
    my %new_taxon_names = ();

    # read in optional renaming spreadsheet
    if ($args{$RENAME_OPTION})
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
    
    # gather sequence lengths (either from input directory, or from separate directory of matching, processed files
    my $lengths_directory_to_use = $args{$LENGTHS_OPTION} || $args{$INPUT_OPTION};

    opendir(LENGTHS_DIR, $lengths_directory_to_use) || die "ERROR: could not open directory '$lengths_directory_to_use' for read";

    my %longest_sequences = ();

    foreach my $file (readdir(LENGTHS_DIR))
    {
	if ($file =~ /(.*?)\Q$lengths_extension_to_use\E$/o)
	{
	    my $gene_name = $1;

	    my %sequence_lengths = ();
	    
	    my $input_file = $lengths_directory_to_use . $DIRECTORY_DELIMITER . $file;

	    open(INPUT, $input_file) || die "ERROR: could not open file '$input_file' for read";

	    my ($current_taxon_name, $current_sequence_id, $current_sequence_length) = ("", "", 0);
	    
	    while (<INPUT>)
	    {
		chomp;

		if (/^>(.*)/)
		{
		    my $record_name = $1;
		    
		    if ($current_sequence_length)
		    {
			$sequence_lengths{$current_taxon_name}->{$current_sequence_id} = $current_sequence_length;
			
			$current_sequence_length = 0;
		    }
		    
		    if ($record_name !~ /$FASTA_HEADER_TAXON_SEQUENCE_ID_SEPARATOR/o)
		    {
			die "ERROR: in file '$input_file', FASTA header '$record_name' is not delimited by " .
			    "'$FASTA_HEADER_TAXON_SEQUENCE_ID_SEPARATOR'";
		    }
		    
		    ($current_taxon_name, $current_sequence_id) = split($FASTA_HEADER_TAXON_SEQUENCE_ID_SEPARATOR, $record_name);

		    if ($args{$RENAME_OPTION})
		    {
			if (not defined $new_taxon_names{$current_taxon_name})
			{
			    die "ERROR: new name for '$current_taxon_name' not defined in '-$RENAME_OPTION'";
			}
			
			$current_taxon_name = $new_taxon_names{$current_taxon_name};
		    }
		}
		else
		{
		    $current_sequence_length += length($_);
		}
	    }

	    # record the length of the last record in the file
	    if ($current_sequence_length)
	    {
		$sequence_lengths{$current_taxon_name}->{$current_sequence_id} = $current_sequence_length;
	    }

	    close INPUT || die "ERROR: could not close file '$input_file' after read";

	    # identify the longest sequence per taxon
	    foreach my $taxon_name (keys %sequence_lengths)
	    {
		my @sorted_lengths = sort { $b <=> $a } values %{$sequence_lengths{$taxon_name}};

		my $longest_length = shift @sorted_lengths;

		# go through sequences in sorted order to find the first one matching the longest length, so that
		# in the case of two sequences of the same length, the output is deterministic
		foreach my $sequence_id (sort keys %{$sequence_lengths{$taxon_name}})
		{
		    if ($sequence_lengths{$taxon_name}->{$sequence_id} == $longest_length)
		    {
			$longest_sequences{$gene_name}->{$taxon_name} = $sequence_id;

			last;
		    }
		}
	    }
	}
    }
    
    closedir LENGTHS_DIR || die "ERROR: could not close directory '$lengths_directory_to_use' after read";
    
    # for each input file, print the set of longest sequences per taxon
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

	    # in case there are two sequences for the same taxon with the same sequence ID, keep track and only print one
	    my %sequence_ids_printed = ();
	    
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

		    # in case $SPECIES_OPTION is specified, retain the original name for counting purposes
		    my $input_taxon_name = $taxon_name;
		    
		    if ($args{$RENAME_OPTION})
		    {
			if (not defined $new_taxon_names{$input_taxon_name})
			{
			    die "ERROR: new name for '$input_taxon_name' not defined in '-$RENAME_OPTION'";
			}

			$taxon_name = $new_taxon_names{$input_taxon_name};
		    }

		    if (not defined $longest_sequences{$gene_name}->{$taxon_name})
		    {
			die "ERROR: for gene '$gene_name', sequence missing from file '$lengths_directory_to_use' for " .
			    "taxon '$taxon_name'";
		    }

		    # print this sequence if it is the longest for this taxon
		    if ($sequence_id eq $longest_sequences{$gene_name}->{$taxon_name} &&
			(not defined $sequence_ids_printed{$taxon_name}->{$sequence_id}))
		    {
			if (not $args{$TEST_OPTION})
			{
			    print OUTPUT ">" . $taxon_name . $FASTA_HEADER_TAXON_SEQUENCE_ID_SEPARATOR . $sequence_id . "\n";
			}
			
			$printing = 1;
			$sequence_ids_printed{$taxon_name}->{$sequence_id} = 1;
		    }
		    else
		    {
			$printing = 0;
			
			$taxa_affected{$input_taxon_name} = 1;
			$sequences_removed++;

			$total_taxa_affected{$input_taxon_name} = 1;
			$total_genes_affected{$gene_name} = 1;
			$total_sequences_removed++;
		    }
		}
		elsif ($printing && (not $args{$TEST_OPTION}))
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
}

sub help
{
    my $HELP = <<HELP;
Syntax: $0 -$INPUT_OPTION <dir> -$OUTPUT_OPTION <dir> [-$LENGTHS_OPTION <dir>] [-$RENAME_OPTION <txt>] [-$EXTENSION_OPTION <ext>] [-$EXTLENGTHS_OPTION <ext>] [-$FORCE_OPTION] [-$TEST_OPTION]

For each file in a directory of FASTA files, create an output file
with the single longest sequence for each taxon.

Taxon names must be delimited from sequence IDs by '$FASTA_HEADER_TAXON_SEQUENCE_ID_SEPARATOR'.

Columns in optional tab-delimited spreadsheet '-$RENAME_OPTION':
Name in input files: $TAXON_NAME_COLUMN
New name in output files: $NEW_NAME_COLUMN

    -$HELP_OPTION : print this message
    -$INPUT_OPTION : input directory
    -$OUTPUT_OPTION : output directory
    -$LENGTHS_OPTION : measure sequence lengths from this directory instead
               of '-$INPUT_OPTION' (for example, a set of files resulting from
               running PREQUAL)
    -$RENAME_OPTION : rename taxa, and print the longest sequence for each new name
    -$EXTENSION_OPTION : extension for input files (default $DEFAULT_INPUT_FASTA_EXTENSION)
    -$EXTLENGTHS_OPTION : extension for files in '-$LENGTHS_OPTION' (default $PREQUAL_OUTPUT_EXTENSION)
    -$FORCE_OPTION : run even if previous output files exist
    -$TEST_OPTION : do not launch commands or write files, only print what would have run

HELP

    print STDERR $HELP;
}

&main();
