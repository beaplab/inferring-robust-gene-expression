#!/usr/bin/env perl

use warnings;
use strict;

# in order to search for modules in the directory where this script is located
use File::Basename;
use Cwd;
use lib dirname (&Cwd::abs_path(__FILE__));

# modules in this distribution
use GetOptions;
use FASTAHeaders;
use HMMER3;
use Table;
use Constants qw ($DIRECTORY_DELIMITER $HMM_NAME_COLUMN $HMM_INFO_LENGTH_COLUMN $DEFAULT_INPUT_FASTA_EXTENSION
                  $OUTPUT_FASTA_EXTENSION $HMMSEARCH_EXECUTABLE_PATH
                  $HMMSEARCH_MINIMUM_COVERAGE_FRACTION $HMMSEARCH_MAXIMUM_E_VALUE
                  $FASTA_HEADER_TAXON_SEQUENCE_ID_SEPARATOR);

# names of command line options
my $HELP_OPTION = 'help';
my $TARGET_OPTION = 'target';
my $OUTPUT_OPTION = 'output';
my $INFO_OPTION = 'info';
my $HMM_OPTION = 'hmm';
my $SUMMARY_OPTION = 'summary';
my $EXTENSION_OPTION = 'extension';
my $LIMIT_OPTION = 'limit';
my $TEST_OPTION = 'test';

# types for command line options; see 'Getopt::Long' Perl documentation for information on option types
my %OPTION_TYPES = ($HELP_OPTION => '',
		    $TARGET_OPTION => '=s',
		    $OUTPUT_OPTION => '=s',
		    $INFO_OPTION => '=s',
		    $HMM_OPTION => '=s',
		    $SUMMARY_OPTION => '=s',
		    $EXTENSION_OPTION => '=s',
		    $LIMIT_OPTION => '!',
		    $TEST_OPTION => '!');

sub main 
{
    my %args = &GetOptions::get_options(\%OPTION_TYPES);

    if ($args{$HELP_OPTION} || (not ($args{$TARGET_OPTION} && $args{$OUTPUT_OPTION} && $args{$INFO_OPTION} &&
				     $args{$HMM_OPTION})))
    {
	&help();
	exit;
    }

    my $extension_to_use = $args{$EXTENSION_OPTION} || $DEFAULT_INPUT_FASTA_EXTENSION;

    # read in HMM lengths (for determining alignment coverage fractions) and delete output files (if they exist)
    open(INFO, $args{$INFO_OPTION}) || die "ERROR: could not open file '$args{$INFO_OPTION}' for read";

    my $info_header = <INFO>;

    my %input_column_headers = &Table::get_column_header_indices([$HMM_NAME_COLUMN, $HMM_INFO_LENGTH_COLUMN],
								 $info_header);

    my $row_count = 1;

    my %hmm_lengths = ();

    while (<INFO>)
    {
	chomp;

	$row_count++;

	my @columns = split("\t");

	my ($gene_hmm, $length) = ($columns[$input_column_headers{$HMM_NAME_COLUMN}],
				   $columns[$input_column_headers{$HMM_INFO_LENGTH_COLUMN}]);

	if ((not defined $gene_hmm) || (not defined $length) || $length == -1)
	{
	    die "ERROR: row $row_count missing HMM name or length";
	}
	
	$hmm_lengths{$gene_hmm} = $length;

	# remove any existing output files, since we will only be opening them in append mode later
	my $output_fasta_file = $args{$OUTPUT_OPTION} . $DIRECTORY_DELIMITER . $gene_hmm . $OUTPUT_FASTA_EXTENSION;

	if (-e $output_fasta_file && (not $args{$TEST_OPTION}))
	{
	    unlink $output_fasta_file || die "ERROR: could not remove file '$output_fasta_file'";
	}
    }

    close INFO || die "ERROR: could not close file '$args{$INFO_OPTION}' after read";

    # gather the list of input files and their species names
    my %input_fasta_files = ();

    if (-d $args{$TARGET_OPTION})
    {
	opendir(DIR, $args{$TARGET_OPTION}) || die "ERROR: could not open directory '$args{$TARGET_OPTION}' for read";
	
	foreach my $file_name (readdir(DIR))
	{
	    if ($file_name =~ /(.*?)\Q$extension_to_use\E$/o)
	    {
		my $species_name = $1;
		
		$input_fasta_files{$species_name} = $args{$TARGET_OPTION} . $DIRECTORY_DELIMITER . $file_name;
	    }
	}
	
	closedir DIR || die "ERROR: could not close directory '$args{$TARGET_OPTION}' after read";
    }
    else
    {
	my @directory_tokens = split($DIRECTORY_DELIMITER, $args{$TARGET_OPTION});
	
	my $file_name = pop @directory_tokens;
	
	my @file_name_tokens = split(/\./, $file_name);

	pop @file_name_tokens;
	
	my $species_name = join(".", @file_name_tokens);
	
	$input_fasta_files{$species_name} = $args{$TARGET_OPTION};
    }

    if ($args{$SUMMARY_OPTION})
    {
	open(SUMMARY, ">", $args{$SUMMARY_OPTION}) || die "ERROR: could not open file '$args{$SUMMARY_OPTION}' for write";

	print SUMMARY join("\t", ("Gene_HMM", "Species", "E_Value", "Coverage", "Selected", "Target_ID")) . "\n";
    }

    print STDOUT "searching " . scalar(keys %input_fasta_files) . " species\n";

    # counter for the number of species searched
    my $species_counter = 0;
    
    # run hmmsearch with all HMMs and identify hits passing criteria, species by species
    foreach my $species_name (sort keys %input_fasta_files)
    {
	print STDOUT "--- $species_name ---\n";
	
	$species_counter++;
	
	# first retrieve all of the sequences in the target FASTA file
	my %target_sequences = ();
	    
	if (not $args{$TEST_OPTION})
	{
	    open(INPUT, $input_fasta_files{$species_name}) || die "ERROR: could not open file " .
		"'$input_fasta_files{$species_name}' for read";
	    
	    my $current_sequence_id = "";
	    
	    while (<INPUT>)
	    {
		chomp;
		
		if (/^>/)
		{
		    $current_sequence_id = &FASTAHeaders::fasta_header_to_sequence_id($_);
		}
		else
		{
		    $target_sequences{$current_sequence_id} .= $_;
		}
	    }
	    
	    close INPUT || die "ERROR: could not close file '$input_fasta_files{$species_name}' after read";
	}

	# run hmmsearch
	my ($e_values, $hmm_coverage_lengths, $target_headers) =
	    &HMMER3::run_and_parse_hmmer($args{$HMM_OPTION}, $input_fasta_files{$species_name}, 0, $args{$TEST_OPTION});

	if ($args{$TEST_OPTION})
	{
	    if ($args{$LIMIT_OPTION} && $species_counter == $args{$LIMIT_OPTION})
	    {
		last;
	    }
	    else
	    {
		next;
	    }
	}
	
	# Record the minimum E-values by gene/HMM (for selecting best hits)
	my %min_e_values_by_gene_hmm = ();

	foreach my $gene_hmm (keys %$e_values)
	{
	    if (not defined $hmm_lengths{$gene_hmm})
	    {
		die "ERROR: info for HMM '$gene_hmm' missing in '$args{$INFO_OPTION}'";
	    }
	    
	    foreach my $target_name (keys %{$e_values->{$gene_hmm}})
	    {
		if ((not defined $min_e_values_by_gene_hmm{$gene_hmm}) ||
		    $e_values->{$gene_hmm}->{$target_name} < $min_e_values_by_gene_hmm{$gene_hmm})
		{
		    $min_e_values_by_gene_hmm{$gene_hmm} = $e_values->{$gene_hmm}->{$target_name};
		}
	    }
	}

	# Record the minimum E-value by target sequence, to select the best hit from each protein versus
	# all genes/HMMs (the "reciprocal" approach)
	my %min_e_values_by_protein = ();

	foreach my $gene_hmm (keys %$e_values)
	{
	    foreach my $target_name (keys %{$e_values->{$gene_hmm}})
	    {
		if ((not defined $min_e_values_by_protein{$target_name}) ||
		    $e_values->{$gene_hmm}->{$target_name} < $min_e_values_by_protein{$target_name})
		{
		    $min_e_values_by_protein{$target_name} = $e_values->{$gene_hmm}->{$target_name};
		}
	    }
	}
	
	# In case the same target protein has two equal minimum E-values, keep track of when target proteins are selected,
	# so that each will only be included once
	my %targets_selected = ();
	
	my $selected_counter = 0;
	
	# Go through genes/HMMs and target sequences in sorted order, such that, in the case of a tied lowest E-value,
	# the first alphabetical one will always be chosen (and thus the process should be deterministic)
	foreach my $gene_hmm (sort { lc($a) cmp lc($b) } keys %$e_values)
	{
	    # Keep track of when a hit for the gene has been found, to select only one hit for each gene in the case
	    # of tied lowest E-values
	    my $found_hit_for_gene = 0;
	    
	    foreach my $target_name (sort keys %{$e_values->{$gene_hmm}})
	    {
		my $target_id = &FASTAHeaders::fasta_header_to_sequence_id(">" . $target_headers->{$gene_hmm}->{$target_name});
		my $selected_or_rejected_message;
		
		if ($e_values->{$gene_hmm}->{$target_name} != $min_e_values_by_gene_hmm{$gene_hmm})
		{
		    $selected_or_rejected_message = "not_best_hit";
		}
		elsif ($e_values->{$gene_hmm}->{$target_name} != $min_e_values_by_protein{$target_name})
		{
		    $selected_or_rejected_message = "not_min_E_value_for_protein";
		}
		elsif ($hmm_coverage_lengths->{$gene_hmm}->{$target_name} / $hmm_lengths{$gene_hmm} <
		       $HMMSEARCH_MINIMUM_COVERAGE_FRACTION)
		{
		    $selected_or_rejected_message = "low_coverage";
		}
		elsif ($e_values->{$gene_hmm}->{$target_name} > $HMMSEARCH_MAXIMUM_E_VALUE)
		{
		    $selected_or_rejected_message = "high_E_value";
		}
		elsif ($found_hit_for_gene)
		{
		    $selected_or_rejected_message = "tied_lowest_E_value_for_gene";
		}
		elsif (defined $targets_selected{$target_name})
		{
		    $selected_or_rejected_message = "tied_lowest_E_value_for_protein";
		}
		# select this target: it is the lowest E-value for this protein to any other HMM, it is the lowest E-value
		# for the HMM against this species, it has sufficient coverage, it passes the E-value
		# threshold, and it has not been used for another gene/HMM
		else
		{
		    $targets_selected{$target_name} = 1;

		    $found_hit_for_gene = 1;
		    
		    $selected_counter++;
		    
		    $selected_or_rejected_message = "selected";
		    
		    my $output_fasta_file = $args{$OUTPUT_OPTION} . $DIRECTORY_DELIMITER . $gene_hmm .
			$OUTPUT_FASTA_EXTENSION;
		    
		    if (not defined $target_sequences{$target_id})
		    {
			die "ERROR: for species '$species_name', no sequence for '$target_id'";
		    }
		    
		    open(OUTPUT_FASTA, ">>", $output_fasta_file) || die "ERROR: could not open file " .
			"'$output_fasta_file' for write";
		    
		    print OUTPUT_FASTA ">" . $species_name . $FASTA_HEADER_TAXON_SEQUENCE_ID_SEPARATOR . $target_id . "\n";
		    print OUTPUT_FASTA $target_sequences{$target_id} . "\n";
		    
		    close OUTPUT_FASTA || die "ERROR: could not close file '$output_fasta_file' after write";
		}

		if ($args{$SUMMARY_OPTION})
		{
		    print SUMMARY join("\t", ($gene_hmm, $species_name, $e_values->{$gene_hmm}->{$target_name},
					      sprintf("%.2f", $hmm_coverage_lengths->{$gene_hmm}->{$target_name} /
						      $hmm_lengths{$gene_hmm}),
					      $selected_or_rejected_message, $target_id)) . "\n";
		}
	    }
	}
	
	print STDOUT "selected proteins for $selected_counter gene HMMs\n";

	if ($args{$LIMIT_OPTION} && $species_counter == $args{$LIMIT_OPTION})
	{
	    last;
	}
    }
    
    if ($args{$SUMMARY_OPTION})
    {
	close SUMMARY || die "ERROR: could not close file '$args{$SUMMARY_OPTION}' after write";
    }
}

sub help
{
    my $HELP = <<HELP;
Syntax: $0 -$TARGET_OPTION <file or dir> -$OUTPUT_OPTION <dir> -$INFO_OPTION <txt> -$HMM_OPTION <hmm> [-$SUMMARY_OPTION <txt>] [-$EXTENSION_OPTION <ext>] [-$LIMIT_OPTION <int>] [-$TEST_OPTION]

Search the FASTA files in '-$TARGET_OPTION' with the set of HMMs in
'-$HMM_OPTION'. Select a maximum of one hit per gene/HMM per species,
subject to the following criteria:

1. Fraction of the HMM matched >= $HMMSEARCH_MINIMUM_COVERAGE_FRACTION
2. Maximum E-value $HMMSEARCH_MAXIMUM_E_VALUE
3. Only select hits whose E-value against the HMM is equal
   to the lowest E-value for the hit against any HMM (somewhat
   approximating a best-reciprocal approach)

Uses hmmsearch single best domain hit per target sequence, and
alignment coordinates from the HMM query (not the alignment
coordinates within the hit).

Prints the sequences of selected hits to '-$OUTPUT_OPTION', with one
output file per gene/HMM. Overwrites existing files in the directory.

Columns expected in '-$INFO_OPTION':
$HMM_NAME_COLUMN, $HMM_INFO_LENGTH_COLUMN

hmmsearch executable: $HMMSEARCH_EXECUTABLE_PATH

    -$HELP_OPTION : print this message
    -$TARGET_OPTION : file or directory of FASTA files to search, one file per species
    -$OUTPUT_OPTION : output directory for search results, one file per gene/HMM
    -$INFO_OPTION : tab-delimited spreadsheet of HMM lengths (for calculating coverage)
    -$HMM_OPTION : file containing HMMs with which to search
    -$SUMMARY_OPTION : optional tab-delimited text summary file for all hmmsearch hits,
               not just those that were selected
    -$EXTENSION_OPTION : extension for input FASTA files (default $DEFAULT_INPUT_FASTA_EXTENSION)
    -$LIMIT_OPTION : only search this many target FASTA files
    -$TEST_OPTION : do not launch commands or write files, only print what would have run

HELP

    print STDERR $HELP;
}

&main();
