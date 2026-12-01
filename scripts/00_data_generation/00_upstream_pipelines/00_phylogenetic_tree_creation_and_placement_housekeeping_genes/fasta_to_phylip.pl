#!/usr/bin/env perl

use warnings;
use strict;

# constant in core Perl modules for seek()
use Fcntl qw (SEEK_SET);

# in order to search for modules in the directory where this script is located
use File::Basename;
use Cwd;
use lib dirname (&Cwd::abs_path(__FILE__));

# modules in this distribution
use GetOptions;
use Constants qw ($DIRECTORY_DELIMITER $DEFAULT_INPUT_FASTA_EXTENSION $OUTPUT_PHYLIP_EXTENSION);

# names of command line options
my $HELP_OPTION = 'help';
my $INPUT_OPTION = 'input';
my $OUTPUT_OPTION = 'output';
my $TRUNCATE_OPTION = 'truncate';
my $EXTENSION_OPTION = 'extension';
my $FORCE_OPTION = 'force';
my $LIMIT_OPTION = 'limit';
my $TEST_OPTION = 'test';

# types for command line options; see 'Getopt::Long' Perl documentation for information on option types
my %OPTION_TYPES = ($HELP_OPTION => '',
		    $INPUT_OPTION => '=s',
		    $OUTPUT_OPTION => '=s',
		    $TRUNCATE_OPTION => '!',
		    $EXTENSION_OPTION => '=s',
		    $FORCE_OPTION => '!',
		    $LIMIT_OPTION => '=i',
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

    my $files_converted = 0;

    # process files in sorted order (case insensitive), to make it easy to follow progress
    foreach my $file (sort { lc($a) cmp lc($b) } @files)
    {
	if ($file =~ /(.*?)\Q$extension_to_use\E$/o)
	{
	    my $gene_name = $1;
	    
	    print STDOUT "--- $gene_name ---\n";
	    
	    my $input_fasta_file = $args{$INPUT_OPTION} . $DIRECTORY_DELIMITER . $file;
	    my $output_phylip_file = $args{$OUTPUT_OPTION} . $DIRECTORY_DELIMITER . $gene_name . $OUTPUT_PHYLIP_EXTENSION;

	    if (-e $output_phylip_file && (not -z $output_phylip_file) && (not $args{$FORCE_OPTION}))
	    {
		print STDOUT "Skipping '$input_fasta_file', output file '$output_phylip_file' already exists\n";

		next;
	    }

	    open(INPUT, $input_fasta_file) || die "ERROR: could not open file '$input_fasta_file' for read";

	    my ($number_records, $number_characters, $current_sequence_length) = (0, 0, 0);

	    # first pass through the input file: count the number of characters in the alignment, and the number of records
	    while (<INPUT>)
	    {
		if (/^>/)
		{
		    if ($current_sequence_length)
		    {
			if (not $number_characters)
			{
			    $number_characters = $current_sequence_length;
			}
			elsif ($current_sequence_length != $number_characters)
			{
			    chomp;
			    
			    die "ERROR: number of characters in '$_' ($current_sequence_length) does not match number in " .
				"first record ($number_characters)";
			}
		    }
		    
		    $current_sequence_length = 0;

		    $number_records++;
		}
		else
		{
		    chomp;
		    
		    # remove any spaces in the sequence in order to obtain an accurate character count
		    s/ //g;

		    $current_sequence_length += length($_);
		}
	    }

	    if (not $args{$TEST_OPTION})
	    {
		open(OUTPUT, ">" . $output_phylip_file) || die "ERROR: could not open file '$output_phylip_file' for write";
		
		# print out the PHYLIP header
		print OUTPUT $number_records . " " . $number_characters;
		
		# return to the beginning of the input file
		seek(INPUT, 0, SEEK_SET);
		
		# second pass: print each record
		while (<INPUT>)
		{
		    chomp;
		    
		    if (/^>(.*)/)
		    {
			print OUTPUT "\n";
			
			my $record_name = $1;
			
			if ($args{$TRUNCATE_OPTION})
			{
			    $record_name = substr($record_name, 0, 10);
			}
			
			print OUTPUT sprintf("%-10s", $record_name) . " ";
		    }
		    else
		    {
			print OUTPUT $_;
		    }
		}
		
		# print a new line after the last record
		print OUTPUT "\n";

		close OUTPUT || die "ERROR: could not close file '$output_phylip_file' after write";
	    }
	
	    close INPUT || die "ERROR: could not close file '$input_fasta_file' after read";

	    $files_converted++;

	    if ($args{$LIMIT_OPTION} && $files_converted == $args{$LIMIT_OPTION})
	    {
		last;
	    }
	}
    }

    print STDOUT "\nfiles converted: $files_converted\n";
}

sub help
{
    my $HELP = <<HELP;
Syntax: $0 -$INPUT_OPTION <dir> -$OUTPUT_OPTION <dir> [-$TRUNCATE_OPTION] [-$EXTENSION_OPTION <ext>] [-$FORCE_OPTION] [-$LIMIT_OPTION <int>] [-$TEST_OPTION]

For each file in an input directory of aligned FASTA files, create an
equivalent output file in the output directory in PHYLIP format.

PHYLIP format is required for input alignments to PaPaRa.

Output extension: $OUTPUT_PHYLIP_EXTENSION

    -$HELP_OPTION : print this message
    -$INPUT_OPTION : input directory
    -$OUTPUT_OPTION : output directory
    -$TRUNCATE_OPTION : truncate record names to 10 characters, to comply with strict
                PHYLIP format (not necessary for RAxML); NOTE: does not check whether
                truncated record names are unique
    -$EXTENSION_OPTION : extension for input files (default $DEFAULT_INPUT_FASTA_EXTENSION)
    -$FORCE_OPTION : run even if previous output files exist
    -$LIMIT_OPTION : only convert this many alignments
    -$TEST_OPTION : do not launch commands or write files, only print what would have run

HELP

    print STDERR $HELP;
}

&main();
