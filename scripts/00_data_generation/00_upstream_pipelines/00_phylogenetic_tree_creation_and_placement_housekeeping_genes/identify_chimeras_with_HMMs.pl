#!/usr/bin/env perl

use warnings;
use strict;

# in order to search for modules in the directory where this script is located
use File::Basename;
use Cwd;
use lib dirname (&Cwd::abs_path(__FILE__));

# modules in this distribution
use GetOptions;
use HMMER3;
use Table;
use Constants qw ($DIRECTORY_DELIMITER $DEFAULT_INPUT_FASTA_EXTENSION $HMMSEARCH_EXECUTABLE_PATH 
                  $HMM_NAME_COLUMN $GENE_NAME_COLUMN $FASTA_HEADER_TAXON_SEQUENCE_ID_SEPARATOR
                  $TAXON_NAME_COLUMN $GENE_NAME_COLUMN $SEQUENCE_ID_COLUMN);

# names of command line options
my $HELP_OPTION = 'help';
my $TARGET_OPTION = 'target';
my $OUTPUT_OPTION = 'output';
my $HMM_OPTION = 'hmm';
my $SKIP_OPTION = 'skip';
my $SUMMARY_OPTION = 'summary';
my $EXTENSION_OPTION = 'extension';
my $LIMIT_OPTION = 'limit';
my $FORCE_OPTION = 'force';
my $TEST_OPTION = 'test';

# types for command line options; see 'Getopt::Long' Perl documentation for information on option types
my %OPTION_TYPES = ($HELP_OPTION => '',
		    $TARGET_OPTION => '=s',
		    $OUTPUT_OPTION => '=s',
		    $HMM_OPTION => '=s',
		    $SKIP_OPTION => '=s',
		    $EXTENSION_OPTION => '=s',
		    $LIMIT_OPTION => '!',
		    $FORCE_OPTION => '!',
		    $TEST_OPTION => '!');

sub main 
{
    my %args = &GetOptions::get_options(\%OPTION_TYPES);

    if ($args{$HELP_OPTION} || (not ($args{$TARGET_OPTION} && $args{$OUTPUT_OPTION} && $args{$HMM_OPTION})))
    {
	&help();
	exit;
    }

    my $extension_to_use = $args{$EXTENSION_OPTION} || $DEFAULT_INPUT_FASTA_EXTENSION;

    # read in target genes to skip for each hmm, if specified
    my %genes_to_skip_by_hmm = ();

    if ($args{$SKIP_OPTION})
    {
	open(SKIP, $args{$SKIP_OPTION}) || die "ERROR: could not open file '$args{$SKIP_OPTION}' for read";
	
	my $skip_header = <SKIP>;
	
	my %input_column_headers = &Table::get_column_header_indices([$HMM_NAME_COLUMN, $GENE_NAME_COLUMN],
								     $skip_header);
	
	my $row_count = 1;
	
	while (<SKIP>)
	{
	    chomp;
	    
	    $row_count++;
	    
	    my @columns = split("\t");
	    
	    my ($hmm_name, $gene_name) = ($columns[$input_column_headers{$HMM_NAME_COLUMN}],
					  $columns[$input_column_headers{$GENE_NAME_COLUMN}]);
	    
	    if ((not defined $hmm_name) || (not defined $gene_name))
	    {
		die "ERROR: row $row_count missing HMM name or gene name";
	    }
	    
	    $genes_to_skip_by_hmm{$hmm_name}->{$gene_name} = 1;
	}
	
	close SKIP || die "ERROR: could not close file '$args{$SKIP_OPTION}' after read";
    }
    
    # gather the list of input files and their species names
    my %input_fasta_files = ();

    if (-d $args{$TARGET_OPTION})
    {
	opendir(DIR, $args{$TARGET_OPTION}) || die "ERROR: could not open directory '$args{$TARGET_OPTION}' for read";
	
	foreach my $file_name (readdir(DIR))
	{
	    if ($file_name =~ /(.*?)\Q$extension_to_use\E$/o)
	    {
		my $gene_name = $1;
		
		$input_fasta_files{$gene_name} = $args{$TARGET_OPTION} . $DIRECTORY_DELIMITER . $file_name;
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
	
	my $gene_name = join(".", @file_name_tokens);
	
	$input_fasta_files{$gene_name} = $args{$TARGET_OPTION};
    }

    # if the output file was overwritten or appended, save the message for the end
    my $overwrite_append_message = "";
    
    # column header indices for the output file (implemented in case the output file is opened in append mode,
    # to use the column order of the existing file)
    my %output_column_headers = ();

    # if the output file does not exist, or if force is specified, open it for write and print the header
    if ((not -e $args{$OUTPUT_OPTION}) || -z $args{$OUTPUT_OPTION} || $args{$FORCE_OPTION})
    {
	if ($args{$FORCE_OPTION})
	{
	    $overwrite_append_message = "Output file '$args{$OUTPUT_OPTION}' exists, overwriting\n";
	}

	$output_column_headers{$TAXON_NAME_COLUMN} = 0;
	$output_column_headers{$GENE_NAME_COLUMN} = 1;
	$output_column_headers{$SEQUENCE_ID_COLUMN} = 2;
	$output_column_headers{$HMM_NAME_COLUMN} = 3;

	if (not $args{$TEST_OPTION})
	{
	    open(OUTPUT, ">", $args{$OUTPUT_OPTION}) || die "ERROR: could not open file '$args{$OUTPUT_OPTION}' for write";

	    print OUTPUT join("\t", ($TAXON_NAME_COLUMN, $GENE_NAME_COLUMN, $SEQUENCE_ID_COLUMN, $HMM_NAME_COLUMN)) . "\n";
	}
    }
    # otherwise, open the file in read mode to get the current column ordering, then open in append mode
    else
    {
	$overwrite_append_message = "Output file '$args{$OUTPUT_OPTION}' exists, appending\n";

	open(OUTPUT, $args{$OUTPUT_OPTION}) || die "ERROR: could not open file '$args{$OUTPUT_OPTION}' to read header";
	
	my $output_header = <OUTPUT>;
	
	%output_column_headers = &Table::get_column_header_indices([$TAXON_NAME_COLUMN, $GENE_NAME_COLUMN, $SEQUENCE_ID_COLUMN,
								    $HMM_NAME_COLUMN],
								   $output_header);

	close OUTPUT || die "ERROR: could not close file '$args{$OUTPUT_OPTION}' after reading header";

	open(OUTPUT, ">>", $args{$OUTPUT_OPTION}) || die "ERROR: could not open file '$args{$OUTPUT_OPTION}' for append";	
    }
    
    # counter for the number of genes searched
    my $gene_counter = 0;
    
    # run hmmsearch with all HMMs and identify hits passing gathering threshold, gene by gene
    foreach my $gene_name (sort { lc ($a) cmp lc($b) } keys %input_fasta_files)
    {
	print STDOUT "--- $gene_name ---\n";
	
	$gene_counter++;
	
	# run hmmsearch with the gathering threshold option (the third argument); ignore the first two return
	# values (E values and coverage lengths), because they are not used (all hits passing the gathering threshold
	# are retained)
	my (undef, undef, $target_headers) =
	    &HMMER3::run_and_parse_hmmer($args{$HMM_OPTION}, $input_fasta_files{$gene_name}, 1, $args{$TEST_OPTION});
	
	if ($args{$TEST_OPTION})
	{
	    if ($args{$LIMIT_OPTION} && $gene_counter == $args{$LIMIT_OPTION})
	    {
		last;
	    }
	    else
	    {
		next;
	    }
	}
	
	# iterate through the query HMMs and hits (in order, so the output is always the same for a given input)
	foreach my $hmm_name (sort { lc($a) cmp lc($b) } keys %$target_headers)
	{
	    if (defined $genes_to_skip_by_hmm{$hmm_name} && defined $genes_to_skip_by_hmm{$hmm_name}->{$gene_name})
	    {
		next;
	    }
	    
	    foreach my $target_header (sort keys %{$target_headers->{$hmm_name}})
	    {
		if ($target_header !~ /$FASTA_HEADER_TAXON_SEQUENCE_ID_SEPARATOR/o)
		{
		    die "ERROR: FASTA header '$target_header' in hmmsearch results is not delimited by " .
			"'$FASTA_HEADER_TAXON_SEQUENCE_ID_SEPARATOR'";
		}
		
		my ($taxon_name, $sequence_id) = split($FASTA_HEADER_TAXON_SEQUENCE_ID_SEPARATOR, $target_header);

		my %output_values = ();

		$output_values{$TAXON_NAME_COLUMN} = $taxon_name;
		$output_values{$GENE_NAME_COLUMN} = $gene_name;
		$output_values{$SEQUENCE_ID_COLUMN} = $sequence_id;
		$output_values{$HMM_NAME_COLUMN} = $hmm_name;

		my @output_values = ();

		foreach my $column_name (sort { $output_column_headers{$a} <=> $output_column_headers{$b} }
					 keys %output_column_headers)
		{
		    push(@output_values, $output_values{$column_name});
		}
		
		print OUTPUT join("\t", @output_values) . "\n";
	    }
	}
	
	if ($args{$LIMIT_OPTION} && $gene_counter == $args{$LIMIT_OPTION})
	{
	    last;
	}
    }

    if (not $args{$TEST_OPTION})
    {
	close OUTPUT || die "ERROR: could not close file '$args{$OUTPUT_OPTION}' after write or append";
    }

    print STDOUT "\n$overwrite_append_message$gene_counter genes searched\n";
}

sub help
{
    my $HELP = <<HELP;
Syntax: $0 -$TARGET_OPTION <dir> -$OUTPUT_OPTION <txt> -$HMM_OPTION <hmm> [-$SKIP_OPTION <txt>] [-$EXTENSION_OPTION <ext>] [-$LIMIT_OPTION <int>] [-$FORCE_OPTION] [-$TEST_OPTION]

Search the FASTA files in '-$TARGET_OPTION' directory with the set of
HMMs in '-$HMM_OPTION' file.

Output all hits that pass the HMMs gathering threshold.

Columns expected in '-$SKIP_OPTION':
$HMM_NAME_COLUMN, $GENE_NAME_COLUMN

hmmsearch executable: $HMMSEARCH_EXECUTABLE_PATH

    -$HELP_OPTION : print this message
    -$TARGET_OPTION : directory of FASTA files to search, one file per gene
    -$OUTPUT_OPTION : output tab-delimited text file of sequences matching HMMs
    -$HMM_OPTION : file containing HMMs with which to search
    -$SKIP_OPTION : optional tab-delimited text file of genes to ignore for given HMMs
    -$EXTENSION_OPTION : extension for input FASTA files (default $DEFAULT_INPUT_FASTA_EXTENSION)
    -$LIMIT_OPTION : only search this many target FASTA files
    -$FORCE_OPTION : overwrite output file, if it exists (otherwise append)
    -$TEST_OPTION : do not launch commands or write files, only print what would have run

HELP

    print STDERR $HELP;
}

&main();
