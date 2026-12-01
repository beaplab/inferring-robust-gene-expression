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
use Constants qw ($DIRECTORY_DELIMITER $HMM_NAME_COLUMN $HMM_INFO_LENGTH_COLUMN $HMM_INFO_NUM_SEQS_COLUMN
                  $DEFAULT_INPUT_FASTA_EXTENSION $HMMBUILD_EXECUTABLE_PATH $HMMBUILD_OUTPUT_EXTENSION);

# names of command line options
my $HELP_OPTION = 'help';
my $INPUT_OPTION = 'input';
my $OUTDIR_OPTION = 'outdir';
my $OUTFILE_OPTION = 'outfile';
my $INFO_OPTION = 'info';
my $EXTENSION_OPTION = 'extension';
my $FORCE_OPTION = 'force';
my $TEST_OPTION = 'test';

# types for command line options; see 'Getopt::Long' Perl documentation for information on option types
my %OPTION_TYPES = ($HELP_OPTION => '',
		    $INPUT_OPTION => '=s',
		    $OUTDIR_OPTION => '=s',
		    $OUTFILE_OPTION => '=s',
		    $INFO_OPTION => '=s',
		    $EXTENSION_OPTION => '=s',
		    $FORCE_OPTION => '!',
		    $TEST_OPTION => '!');

sub main 
{
    my %args = &GetOptions::get_options(\%OPTION_TYPES);

    if ($args{$HELP_OPTION} || (not ($args{$INPUT_OPTION} && $args{$OUTDIR_OPTION} && $args{$OUTFILE_OPTION} &&
				     $args{$INFO_OPTION})))
    {
	&help();
	exit;
    }

    foreach my $directory ($args{$INPUT_OPTION}, $args{$OUTDIR_OPTION})
    {
	if (not -d $directory)
	{
	    die "ERROR: '$directory' is not a directory";
	}
    }

    if (not -w $args{$OUTDIR_OPTION})
    {
	die "ERROR: '$args{$OUTDIR_OPTION}' is not writeable";
    }

    if (not $args{$TEST_OPTION})
    {
	open(OUTPUT_HMMS, ">", $args{$OUTFILE_OPTION}) || die "ERROR: could not open file '$args{$OUTFILE_OPTION}' for write";
	open(INFO, ">", $args{$INFO_OPTION}) || die "ERROR: could not open file '$args{$INFO_OPTION}' for write";

	print INFO join("\t", ($HMM_NAME_COLUMN, $HMM_INFO_LENGTH_COLUMN, $HMM_INFO_NUM_SEQS_COLUMN)) . "\n";
    }
    
    my $extension_to_use = $args{$EXTENSION_OPTION} || $DEFAULT_INPUT_FASTA_EXTENSION;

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
	    my $output_hmm_file = $args{$OUTDIR_OPTION} . $DIRECTORY_DELIMITER . $gene_name . $HMMBUILD_OUTPUT_EXTENSION;

	    if (-e $output_hmm_file && (not -z $output_hmm_file) && (not $args{$FORCE_OPTION}))
	    {
		print STDOUT "Skipping '$file', output file '$output_hmm_file' already exists\n";

		next;
	    }

	    &HMMER3::build_hmm($output_hmm_file, $input_file, $args{$TEST_OPTION});
	    
	    if (not $args{$TEST_OPTION})
	    {
		# parse the output HMM for length, number of sequences
		my ($length, $number_sequences) = (-1, -1);

		open(HMM_FILE, $output_hmm_file) || die "ERROR: could not open file '$output_hmm_file' for read";
		
		while (<HMM_FILE>)
		{
		    if (/^LENG\s+(\d+)/)
		    {
			$length = $1;
		    }
		    elsif (/^NSEQ\s+(\d+)/)
		    {
			$number_sequences = $1;
		    }

		    print OUTPUT_HMMS $_;
		}

		if ($length == -1 || $number_sequences == -1)
		{
		    die "ERROR: could not retrieve length or number of sequences from HMM file '$output_hmm_file'";
		}
		
		print INFO join("\t", ($gene_name, $length, $number_sequences)) . "\n";
		
		close HMM_FILE || die "ERROR: could not close file '$output_hmm_file' after read";
	    }
	}
    }

    if (not $args{$TEST_OPTION})
    {
	close OUTPUT_HMMS || die "ERROR: could not close file '$args{$OUTFILE_OPTION}' after write";
	close INFO || die "ERROR: could not close file '$args{$INFO_OPTION}' after write";
    }
}

sub help
{
    my $HELP = <<HELP;
Syntax: $0 -$INPUT_OPTION <dir> -$OUTDIR_OPTION <dir> -$OUTFILE_OPTION <hmm> -$INFO_OPTION <txt> [-$EXTENSION_OPTION <ext>] [-$FORCE_OPTION] [-$TEST_OPTION]
    
Run hmmbuild on a set of files in the directory '-$INPUT_OPTION' in
order to build HMMs.

Create one output HMM file per input alignment, then concatenate them
into a single file for use in search_species_with_HMMs.pl.

hmmbuild executable path: $HMMBUILD_EXECUTABLE_PATH

Extension for output files: $HMMBUILD_OUTPUT_EXTENSION

    -$HELP_OPTION : print this message
    -$INPUT_OPTION : input directory of alignments
    -$OUTDIR_OPTION : output directory of individual HMMs
    -$OUTFILE_OPTION : single output file of all concatenated HMMs
    -$INFO_OPTION : output file with information on HMMs generated (length, number of
            sequences), for use in subsequent scripts
    -$EXTENSION_OPTION : extension for input files (default $DEFAULT_INPUT_FASTA_EXTENSION)
    -$FORCE_OPTION : run even if previous output files exist
    -$TEST_OPTION : do not launch commands or write files, only print what would have run
   
HELP

    print STDERR $HELP;
}

&main();
