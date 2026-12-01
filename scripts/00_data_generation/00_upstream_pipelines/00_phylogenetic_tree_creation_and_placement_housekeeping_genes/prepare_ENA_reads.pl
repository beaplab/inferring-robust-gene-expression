#!/usr/bin/env perl

use warnings;
use strict;

# core Perl modules
use List::Util;
use Fcntl qw(LOCK_EX);

# in order to search for modules in the directory where this script is located
use File::Basename;
use Cwd;
use lib dirname (&Cwd::abs_path(__FILE__));

# modules in this distribution
use GetOptions;
use Constants qw ($DIRECTORY_DELIMITER $GZIP_EXECUTABLE_PATH $GUNZIP_EXECUTABLE_PATH
                  $PRINSEQ_LOW_COMPLEXITY_CUTOFF $PRINSEQ_WINDOWSIZE $PRINSEQ_WINDOWSTEP
                  @PRINSEQ_WINDOWSIZEARRAY $PRINSEQ_POINTFIVE $PRINSEQ_ONEOVERLOG62 $COMPRESSED_FASTA_EXTENSION
                  $OUTPUT_FILE_NAME_COLUMN $INPUT_READ_PAIRS_COLUMN $PASSING_READ_PAIRS_COLUMN
                  $REJECTED_READ_PAIRS_COLUMN $OUTPUT_FILE_COUNT_COLUMN $INPUT_FILE_NAMES_COLUMN);

# names of command line options
my $HELP_OPTION = 'help';
my $FORWARD_OPTION = 'forward';
my $REVERSE_OPTION = 'reverse';
my $OUTPUT_OPTION = 'output';
my $COUNTS_OPTION = 'counts';
my $SPLIT_OPTION = 'split';
my $HEAD_OPTION = 'head';
my $FORCE_OPTION = 'force';
my $TEST_OPTION = 'test';

# types for command line options; see 'Getopt::Long' Perl documentation for information on option types
my %OPTION_TYPES = ($HELP_OPTION => '',
		    $FORWARD_OPTION => '=s',
		    $REVERSE_OPTION => '=s',
		    $OUTPUT_OPTION => '=s',
		    $COUNTS_OPTION => '=s',
		    $SPLIT_OPTION => '=i',
		    $HEAD_OPTION => '=i',
		    $FORCE_OPTION => '!',
		    $TEST_OPTION => '!');

sub main 
{
    my %args = &GetOptions::get_options(\%OPTION_TYPES);

    if ($args{$HELP_OPTION} || (not ($args{$FORWARD_OPTION} && $args{$REVERSE_OPTION} && $args{$OUTPUT_OPTION} &&
				     $args{$COUNTS_OPTION})))
    {
	&help();
	exit;
    }

    my $split_files_counter = 1;

    my $current_output_file = $args{$OUTPUT_OPTION} . $COMPRESSED_FASTA_EXTENSION;

    if (not $args{$SPLIT_OPTION})
    {
	if (-e $current_output_file)
	{
	    if (not $args{$FORCE_OPTION})
	    {
		print STDOUT "Skipping, output file '$current_output_file' already exists and option '-$FORCE_OPTION' not " .
		    "supplied\n";
		
		exit;
	    }
	    else
	    {
		print STDOUT "Output file '$current_output_file' exists, removing\n";
		
		if (not $args{$TEST_OPTION})
		{
		    unlink $current_output_file || die "ERROR: could not remove file '$current_output_file'";
		}
	    }
	}
    }
    else
    {
        $current_output_file = $args{$OUTPUT_OPTION} . sprintf(".%04d", $split_files_counter) . $COMPRESSED_FASTA_EXTENSION;

	if (-e $current_output_file)
	{
	    if (not $args{$FORCE_OPTION})
	    {
		print STDOUT "Skipping, first split output file '$current_output_file' already exists and option " .
		    "'-$FORCE_OPTION' not supplied\n";
		
		exit;
	    }
	    else
	    {
		print STDOUT "First split output file '$current_output_file' exists, removing\n";
		
		if (not $args{$TEST_OPTION})
		{
		    unlink $current_output_file || die "ERROR: could not remove file '$current_output_file'";
		}
	    }
	}
    }
    
    if (not $args{$TEST_OPTION})
    {
	open(OUTPUT, "| $GZIP_EXECUTABLE_PATH -c > $current_output_file") || die "ERROR: could not open file " .
	    "'$current_output_file' for gzipped write";
    }
    
    my @forward_input_files = split(",", $args{$FORWARD_OPTION});
    my @reverse_input_files = split(",", $args{$REVERSE_OPTION});

    if (scalar(@forward_input_files) != scalar(@reverse_input_files))
    {
	die "ERROR: different number of forward (" . scalar(@forward_input_files) . ") and reverse (" .
	    scalar(@reverse_input_files) . ") input files provided";
    }

    my @output_file_directory_tokens = split($DIRECTORY_DELIMITER, $args{$OUTPUT_OPTION});
    my $output_file_name = pop @output_file_directory_tokens;

    my @input_file_names = ();
    
    my ($input_read_pairs, $passing_read_pairs, $rejected_read_pairs) = (0, 0, 0);

    for (my $input_index = 0; $input_index < scalar(@forward_input_files); $input_index++)
    {
	print STDOUT "filter $forward_input_files[$input_index], $reverse_input_files[$input_index]\n";

	if ($args{$TEST_OPTION})
	{
	    next;
	}

	my @forward_file_directory_tokens = split($DIRECTORY_DELIMITER, $forward_input_files[$input_index]);
	my $forward_file_name = pop @forward_file_directory_tokens;
	
	my @reverse_file_directory_tokens = split($DIRECTORY_DELIMITER, $reverse_input_files[$input_index]);
	my $reverse_file_name = pop @reverse_file_directory_tokens;

	push(@input_file_names, ($forward_file_name, $reverse_file_name));
	    
	open(FORWARD_INPUT, "$GUNZIP_EXECUTABLE_PATH -c $forward_input_files[$input_index] |") ||
	    die "ERROR: could not open file '$forward_input_files[$input_index]' for gzipped read";
	open(REVERSE_INPUT, "$GUNZIP_EXECUTABLE_PATH -c $reverse_input_files[$input_index] |") ||
	    die "ERROR: could not open file '$reverse_input_files[$input_index]' for gzipped read";

	# each FASTQ record is composed of four lines: initial header, sequence, second header and quality scores
	while (<FORWARD_INPUT>)
	{
	    $input_read_pairs++;
	    
	    my $forward_header = $_;
	    my $reverse_header = <REVERSE_INPUT>;
	    
	    my $forward_sequence = <FORWARD_INPUT>;
	    my $reverse_sequence = <REVERSE_INPUT>;
	    
	    chomp $forward_sequence;
	    chomp $reverse_sequence;
	    
	    # only accept read pairs where both reads pass the low complexity filter
	    if (&prinseq_check_complexity($forward_sequence) && &prinseq_check_complexity($reverse_sequence))
	    {
		$passing_read_pairs++;

		# replace the initial @ character (FASTQ format) in the headers with ">" (FASTA format)
		substr($forward_header, 0, 1, ">");
		substr($reverse_header, 0, 1, ">");

		print OUTPUT $forward_header;
		print OUTPUT $forward_sequence . "\n";
		
		print OUTPUT $reverse_header;
		print OUTPUT $reverse_sequence . "\n";

		# read the quality value-associated lines, which are not used for FASTA output
		for (my $index = 0; $index < 2; $index++)
		{
		    my $forward_line = <FORWARD_INPUT>;
		    my $reverse_line = <REVERSE_INPUT>;
		}
		
		if ($args{$HEAD_OPTION} && $passing_read_pairs == $args{$HEAD_OPTION})
		{
		    print STDOUT "reached $passing_read_pairs passing read pairs, skipping remaining read pairs and files\n";
		    
		    last;
		}

		if ($args{$SPLIT_OPTION} && $passing_read_pairs % $args{$SPLIT_OPTION} == 0)
		{
		    close OUTPUT || die "ERROR: could not close file '$current_output_file' after gzipped write";
		    
		    $split_files_counter++;

		    $current_output_file = $args{$OUTPUT_OPTION} . sprintf(".%04d", $split_files_counter) .
			$COMPRESSED_FASTA_EXTENSION;

		    if (-e $current_output_file)
		    {
			if (not $args{$FORCE_OPTION})
			{
			    die "ERROR: first split output file did not exist, but current split output file " .
				"'$current_output_file' unexpectedly exists and '-$FORCE_OPTION' was not supplied\n";
			}
			else
			{
			    print STDOUT "Split output file '$current_output_file' exists, removing\n";
			    
			    if (not $args{$TEST_OPTION})
			    {
				unlink $current_output_file || die "ERROR: could not remove file '$current_output_file'";
			    }
			}
		    }

		    open(OUTPUT, "| $GZIP_EXECUTABLE_PATH -c > $current_output_file") || die "ERROR: could not open file " .
			"'$current_output_file' for gzipped write";
		}
	    }
	    else
	    {
		$rejected_read_pairs++;
		
		for (my $index = 0; $index < 2; $index++)
		{
		    my $forward_line = <FORWARD_INPUT>;
		    my $reverse_line = <REVERSE_INPUT>;
		}
	    }
	}

	# modify standard filehandle close error checking because of gzipped piped input
	if (not close FORWARD_INPUT)
	{
	    # from Perl documentation on close: "If the only problem was that the program exited non-zero,
	    # $! will be set to 0"
	    if ($!)
	    {
		die "ERROR: could not close file '$forward_input_files[$input_index]' after gzipped read: $!";
	    }
	}
	
	if (not close REVERSE_INPUT)
	{
	    if ($!)
	    {
		die "ERROR: could not close file '$reverse_input_files[$input_index]' after gzipped read: $!";
	    }
	}
	
	if ($args{$HEAD_OPTION} && $passing_read_pairs == $args{$HEAD_OPTION})
	{
	    last;
	}
    }

    if (not $args{$TEST_OPTION})
    {
	close OUTPUT || die "ERROR: could not close file '$current_output_file' after gzipped write";
	
	print STDOUT "$input_read_pairs processed, $passing_read_pairs passed, $rejected_read_pairs rejected\n";

	if ($args{$SPLIT_OPTION})
	{
	    print STDOUT "$split_files_counter split output files\n";
	}

	open(COUNTS, ">>", $args{$COUNTS_OPTION}) || die "ERROR: could not open file '$args{$COUNTS_OPTION}' for append";

	# lock the file, to prevent it from being written by another instance of this script
	flock(COUNTS, LOCK_EX);

	# print header if the file was empty
	if (-z $args{$COUNTS_OPTION})
	{
	    print COUNTS join("\t", ($OUTPUT_FILE_NAME_COLUMN, $INPUT_READ_PAIRS_COLUMN, $PASSING_READ_PAIRS_COLUMN,
				     $REJECTED_READ_PAIRS_COLUMN, $OUTPUT_FILE_COUNT_COLUMN,
				     $INPUT_FILE_NAMES_COLUMN)) . "\n";
	}
	
	# print count information
	print COUNTS join("\t", ($output_file_name, $input_read_pairs, $passing_read_pairs, $rejected_read_pairs,
				 $split_files_counter, join(";", @input_file_names))) . "\n";

	# close the file, releasing the lock
	close COUNTS || die "ERROR: could not close file '$args{$COUNTS_OPTION}' after append";
    }
}

###
# Taken from prinseq-lite.pl
#   Date: 2013-11-10
#   Version: 0.20.4 lite
#
# Minor modifications in order to run independently of the prinseq-lite.pl script
# No modifications to underlying logic
#
# http://prinseq.sourceforge.net
#
# Schmieder R and Edwards R: Quality control and preprocessing of metagenomic datasets. Bioinformatics 2011, 27:863-864.
# PMID: 21278185
# DOI: 10.1093/bioinformatics/btr026
sub prinseq_check_complexity
{
    my ($seqn) = @_;
    my $good = 1;
    my %counts;
    my $length = length($seqn);

    my ($rest,$steps,@vals,$str,$num,$bynum);
    if($length <= $PRINSEQ_WINDOWSIZE) {
	$rest = $length;
	$steps = 0;
    } else {
	$steps = int(($length - $PRINSEQ_WINDOWSIZE) / $PRINSEQ_WINDOWSTEP) + 1;
	$rest = $length - $steps * $PRINSEQ_WINDOWSTEP;
	unless($rest > $PRINSEQ_WINDOWSTEP) {
	    $rest += $PRINSEQ_WINDOWSTEP;
	    $steps--;
	}
    }
    $num = $PRINSEQ_WINDOWSIZE-2;
    $bynum = 1/$num;
    $num--;
    my $mean = 0;

    my $dustscore;
    foreach my $i (0..$steps-1) {
	$str = substr($seqn,($i * $PRINSEQ_WINDOWSTEP),$PRINSEQ_WINDOWSIZE);
	%counts = ();
	foreach my $i (@PRINSEQ_WINDOWSIZEARRAY) {
	    $counts{substr($str,$i,3)}++;
	}
	$dustscore = 0;
	foreach(values %counts) {
	    $dustscore += ($_ * ($_ - 1) * $PRINSEQ_POINTFIVE);
	}
	push(@vals,($dustscore * $bynum));
    }
    #last step
    if($rest > 5) {
	$str = substr($seqn,($steps * $PRINSEQ_WINDOWSTEP),$rest);
	%counts = ();
	$num = $rest-2;
	foreach my $i (0..($num - 1)) {
	    $counts{substr($str,$i,3)}++;
	}
	$dustscore = 0;
	foreach(values %counts) {
	    $dustscore += ($_ * ($_ - 1) * $PRINSEQ_POINTFIVE);
	}
	push(@vals,(($dustscore / ($num-1)) * (($PRINSEQ_WINDOWSIZE - 2) / $num)));
    } else {
	push(@vals,31); #to assign a maximum score based on the scaling factor 100/31
    }
    $mean = scalar(@vals) ? &List::Util::sum(@vals) / scalar(@vals) : 0;
    if(int($mean * 100 / 31) > $PRINSEQ_LOW_COMPLEXITY_CUTOFF) {
	$good = 0;
    }
    
    return $good;
}
###

sub help
{
    my $HELP = <<HELP;
Syntax: $0 -$FORWARD_OPTION <fastq> -$REVERSE_OPTION <fastq> -$OUTPUT_OPTION <fasta> -$COUNTS_OPTION <txt> [-$SPLIT_OPTION <int>] [-$HEAD_OPTION <int>] [-$FORCE_OPTION] [-$TEST_OPTION]

Combine pairs of gzipped FASTQ files into output FASTA files, with
consecutive records for paired reads.

Filter out low-complexity reads with DUST as implemented in
prinseq-lite.pl version 0.20.4 (http://prinseq.sourceforge.net;
Schmieder and Edwards 2011 DOI 10.1093/bioinformatics/btr026). Discard
unpaired reads after filtering.

Low-complexity cutoff for DUST: $PRINSEQ_LOW_COMPLEXITY_CUTOFF

    -$HELP_OPTION : print this message
    -$FORWARD_OPTION : comma-delimited list of input forward reads files in gzipped FASTQ format
    -$REVERSE_OPTION : comma-delimited list of input reverse reads files in gzipped FASTQ format
    -$OUTPUT_OPTION : output reads file(s) base name(s) in gzipped FASTA format (without
              $COMPRESSED_FASTA_EXTENSION extension, which will be added)
    -$COUNTS_OPTION : output file for information on number of reads processed and filtered
    -$SPLIT_OPTION : split output files, with the specified maximum number of reads per file
    -$HEAD_OPTION : only print this many reads per output file
    -$FORCE_OPTION : overwrite output file in '-$OUTPUT_OPTION', if it exists (but not '-$COUNTS_OPTION')
    -$TEST_OPTION : do not launch commands or write files, only print what would have run
   
HELP

    print STDERR $HELP;
}

&main();
