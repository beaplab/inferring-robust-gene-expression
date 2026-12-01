#!/usr/bin/env perl

use warnings;
use strict;

# core Perl modules
use POSIX;

# in order to search for modules in the directory where this script is located
use File::Basename;
use Cwd;
use lib dirname (&Cwd::abs_path(__FILE__));

# modules in this distribution
use GetOptions;
use Constants qw ($DIRECTORY_DELIMITER $DEFAULT_INPUT_FASTA_EXTENSION $GENE_NAME_COLUMN $NUMBER_RECORDS_COLUMN
                  $MEAN_LENGTH_COLUMN $MEDIAN_LENGTH_COLUMN $MIN_LENGTH_COLUMN $MAX_LENGTH_COLUMN
                  $STDEV_LENGTH_COLUMN $ALIGNMENT_GAP_CHARACTER);

# names of command line options
my $HELP_OPTION = 'help';
my $INPUT_OPTION = 'input';
my $OUTPUT_OPTION = 'output';
my $NOGAP_OPTION = 'nogap';
my $EXTENSION_OPTION = 'extension';
my $FORCE_OPTION = 'force';

# types for command line options; see 'Getopt::Long' Perl documentation for information on option types
my %OPTION_TYPES = ($HELP_OPTION => '',
		    $INPUT_OPTION => '=s',
		    $OUTPUT_OPTION => '=s',
		    $NOGAP_OPTION => '!',
		    $EXTENSION_OPTION => '=s',
		    $FORCE_OPTION => '!');

sub main 
{
    my %args = &GetOptions::get_options(\%OPTION_TYPES);

    if ($args{$HELP_OPTION} || (not ($args{$INPUT_OPTION} && $args{$OUTPUT_OPTION})))
    {
	&help();
	exit;
    }

    my $extension_to_use = $args{$EXTENSION_OPTION} || $DEFAULT_INPUT_FASTA_EXTENSION;
    
    if (-e $args{$OUTPUT_OPTION} && (not -z $args{$OUTPUT_OPTION}))
    {
	if ($args{$FORCE_OPTION})
	{
	    print STDOUT "Output file '$args{$OUTPUT_OPTION}' already exists, overwriting.\n";
	}
	else
	{
	    print STDOUT "Output file '$args{$OUTPUT_OPTION}' already exists, exiting.\n";

	    exit;
	}
    }

    open(OUTPUT, ">", $args{$OUTPUT_OPTION}) || die "ERROR: could not open file '$args{$OUTPUT_OPTION}' for write";

    print OUTPUT join("\t", ($GENE_NAME_COLUMN, $NUMBER_RECORDS_COLUMN, $MEAN_LENGTH_COLUMN, $MEDIAN_LENGTH_COLUMN,
			     $MIN_LENGTH_COLUMN, $MAX_LENGTH_COLUMN, $STDEV_LENGTH_COLUMN)) . "\n";
    
    opendir(INPUT_DIR, $args{$INPUT_OPTION}) || die "ERROR: could not open directory '$args{$INPUT_OPTION}' for read";

    my @files = readdir(INPUT_DIR);
    
    closedir INPUT_DIR || die "ERROR: could not close directory '$args{$INPUT_OPTION}' after read";

    # process files in sorted order (case insensitive), to make it easy to follow progress
    foreach my $file (sort { lc($a) cmp lc($b) } @files)
    {
	if ($file =~ /(.*?)\Q$extension_to_use\E$/o)
	{
	    my $gene_name = $1;
	    
	    print STDOUT "--- $gene_name ---\n";
	    
	    my $input_file = $args{$INPUT_OPTION} . $DIRECTORY_DELIMITER . $file;

	    my @record_lengths = ();
	    my $total_record_length = 0;

	    my $current_record_length = 0;
	    
	    open(INPUT, $input_file) || die "ERROR: could not open file '$input_file' for read";

	    while (<INPUT>)
	    {
		if (/^>/)
		{
		    if ($current_record_length)
		    {
			push(@record_lengths, $current_record_length);

			$total_record_length += $current_record_length;
			
			$current_record_length = 0;
		    }
		}
		else
		{
		    chomp;

		    if ($args{$NOGAP_OPTION})
		    {
			s/\Q$ALIGNMENT_GAP_CHARACTER\E//g;
		    }
		    
		    $current_record_length += length($_);
		}
	    }

	    # account for the last record in the file
	    if ($current_record_length)
	    {
		push(@record_lengths, $current_record_length);
		
		$total_record_length += $current_record_length;
	    }

	    close INPUT || die "ERROR: could not close file '$input_file' after read";

	    my $number_records = scalar(@record_lengths);
	    
	    if (not $number_records)
	    {
		die "ERROR: input file '$input_file' contains no FASTA records with length > 0";
	    }

	    my @sorted_record_lengths = sort { $a <=> $b } @record_lengths;

	    my $min_record_length = $sorted_record_lengths[0];
	    my $max_record_length = $sorted_record_lengths[$number_records - 1];

	    my $median_record_length;

	    if ($number_records % 2)
	    {
		$median_record_length = $sorted_record_lengths[&POSIX::floor($number_records / 2)];
	    }
	    else
	    {
		$median_record_length = ($sorted_record_lengths[($number_records / 2) - 1] +
					 $sorted_record_lengths[($number_records / 2)]) / 2;
	    }

	    my $mean_record_length = $total_record_length / $number_records;

	    my $sum_squared_deviations_from_mean = 0;

	    foreach my $record_length (@record_lengths)
	    {
		$sum_squared_deviations_from_mean += ($record_length - $mean_record_length) ** 2;
	    }

	    my $population_standard_deviation = sqrt($sum_squared_deviations_from_mean / $number_records);

	    print OUTPUT join("\t", ($gene_name, $number_records, sprintf("%.1f", $mean_record_length),
				     sprintf("%.1f", $median_record_length),
				     $min_record_length, $max_record_length,
				     sprintf("%.1f", $population_standard_deviation))) . "\n";
	}
    }

    close OUTPUT || die "ERROR: could not close file '$args{$OUTPUT_OPTION}' after write";
}

sub help
{
    my $HELP = <<HELP;
Syntax: $0 -$INPUT_OPTION <dir> -$OUTPUT_OPTION <txt> [-$NOGAP_OPTION] [-$EXTENSION_OPTION <ext>] [-$FORCE_OPTION]

Read a directory of FASTA files and produce a tab-delimited text
output file of summary statistics for each file: number of records,
mean, median, minimum and maximum length, and population standard
deviation of length.

    -$HELP_OPTION : print this message
    -$INPUT_OPTION : input directory
    -$OUTPUT_OPTION : output tab-delimited text file
    -$NOGAP_OPTION : ignore the gap character "$ALIGNMENT_GAP_CHARACTER" in FASTA records (default counts gaps,
             such that if the input file is an alignment, all its records will
             have the same length)
    -$EXTENSION_OPTION : extension for input files (default $DEFAULT_INPUT_FASTA_EXTENSION)
    -$FORCE_OPTION : run even if previous output file exists

HELP

    print STDERR $HELP;
}

&main();
