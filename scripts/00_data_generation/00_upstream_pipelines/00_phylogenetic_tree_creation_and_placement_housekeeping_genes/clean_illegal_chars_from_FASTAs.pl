#!/usr/bin/env perl

use warnings;
use strict;

# in order to search for modules in the directory where this script is located
use File::Basename;
use Cwd;
use lib dirname (&Cwd::abs_path(__FILE__));

# modules in this distribution
use GetOptions;
use Constants qw ($DIRECTORY_DELIMITER $DEFAULT_INPUT_FASTA_EXTENSION $OUTPUT_FASTA_EXTENSION
                  $PREQUAL_ILLEGAL_CHARACTERS $PAPARA_ILLEGAL_CHARACTERS);

# names of command line options
my $HELP_OPTION = 'help';
my $INPUT_OPTION = 'input';
my $OUTPUT_OPTION = 'output';
my $EXTENSION_OPTION = 'extension';
my $FORCE_OPTION = 'force';
my $TEST_OPTION = 'test';

# types for command line options; see 'Getopt::Long' Perl documentation for information on option types
my %OPTION_TYPES = ($HELP_OPTION => '',
		    $INPUT_OPTION => '=s',
		    $OUTPUT_OPTION => '=s',
		    $EXTENSION_OPTION => '=s',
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
    
    opendir(INPUT_DIR, $args{$INPUT_OPTION}) || die "ERROR: could not open directory '$args{$INPUT_OPTION}' for read";

    my @files = readdir(INPUT_DIR);
    
    closedir INPUT_DIR || die "ERROR: could not close directory '$args{$INPUT_OPTION}' after read";

    my ($total_genes_affected, $total_sequences_affected, $total_characters_removed) = (0, 0, 0);
    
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

	    my ($current_gene_affected, $current_sequence_affected) = (0, 0);
	    my ($sequences_affected, $characters_removed) = (0, 0);
	    
	    open(INPUT, $input_file) || die "ERROR: could not open file '$input_file' for read";

	    if (not $args{$TEST_OPTION})
	    {
		open(OUTPUT, ">", $output_file) || die "ERROR: could not open file '$output_file' for write";
	    }

	    while (<INPUT>)
	    {
		if (/^>/)
		{
		    if ($current_sequence_affected)
		    {
			$sequences_affected++;
			
			$current_gene_affected = 1;
		    }

		    $current_sequence_affected = 0;
		}
		else
		{
		    my $removed_count = s/[$PREQUAL_ILLEGAL_CHARACTERS$PAPARA_ILLEGAL_CHARACTERS]//iog;

		    if ($removed_count)
		    {
			$characters_removed += $removed_count;

			$current_sequence_affected = 1;
		    }
		}

		if (not $args{$TEST_OPTION})
		{
		    print OUTPUT $_;
		}
	    }

	    # account for the last record in the file
	    if ($current_sequence_affected)
	    {
		$sequences_affected++;
		
		$current_gene_affected = 1;
	    }

	    close INPUT || die "ERROR: could not close file '$input_file' after read";

	    $total_sequences_affected += $sequences_affected;
	    $total_characters_removed += $characters_removed;
	    
	    if ($current_gene_affected)
	    {
		$total_genes_affected++;
	    }
	    
	    if (not $args{$TEST_OPTION})
	    {
		close OUTPUT || die "ERROR: could not close file '$output_file' after write";
	    }
	    
	    print STDOUT "removed $characters_removed characters from $sequences_affected sequences\n";
	}
    }

    print STDOUT "\ntotal removed: $total_characters_removed characters from $total_sequences_affected sequences " .
	"and $total_genes_affected genes\n";
}

sub help
{
    my $HELP = <<HELP;
Syntax: $0 -$INPUT_OPTION <dir> -$OUTPUT_OPTION <dir> [-$EXTENSION_OPTION <ext>] [-$FORCE_OPTION] [-$TEST_OPTION]

Clean the protein sequences in a directory of FASTA files of
characters that are considered illegal by PREQUAL and by
PaPaRa. Output cleaned sequences to the '-$OUTPUT_OPTION' directory.

Illegal characters: $PREQUAL_ILLEGAL_CHARACTERS$PAPARA_ILLEGAL_CHARACTERS

    -$HELP_OPTION : print this message
    -$INPUT_OPTION : input directory
    -$OUTPUT_OPTION : output directory
    -$EXTENSION_OPTION : extension for input files (default $DEFAULT_INPUT_FASTA_EXTENSION)
    -$FORCE_OPTION : run even if previous output files exist
    -$TEST_OPTION : do not launch commands or write files, only print what would have run

HELP

    print STDERR $HELP;
}

&main();
