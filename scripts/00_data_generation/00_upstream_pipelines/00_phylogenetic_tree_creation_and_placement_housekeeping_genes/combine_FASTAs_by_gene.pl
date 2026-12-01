#!/usr/bin/env perl

use warnings;
use strict;

# in order to search for modules in the directory where this script is located
use File::Basename;
use Cwd;
use lib dirname (&Cwd::abs_path(__FILE__));

# modules in this distribution
use GetOptions;
use Constants qw ($DIRECTORY_DELIMITER $OUTPUT_FASTA_EXTENSION $DEFAULT_INPUT_FASTA_EXTENSION);

# names of command line options
my $HELP_OPTION = 'help';
my $INPUT_OPTION = 'input';
my $HMMSEARCH_OPTION = 'hmmsearch';
my $OUTPUT_OPTION = 'output';
my $INPUTLABEL_OPTION = 'inputlabel';
my $HMMSEARCHLABEL_OPTION = 'hmmsearchlabel';
my $EXTENSION_OPTION = 'extension';
my $TEST_OPTION = 'test';

# types for command line options; see 'Getopt::Long' Perl documentation for information on option types
my %OPTION_TYPES = ($HELP_OPTION => '',
		    $INPUT_OPTION => '=s',
		    $HMMSEARCH_OPTION => '=s',
		    $OUTPUT_OPTION => '=s',
		    $INPUTLABEL_OPTION => '=s',
		    $HMMSEARCHLABEL_OPTION => '=s',
		    $EXTENSION_OPTION => '=s',
		    $TEST_OPTION => '!');

sub main 
{
    my %args = &GetOptions::get_options(\%OPTION_TYPES);

    if ($args{$HELP_OPTION} || (not ($args{$INPUT_OPTION} && $args{$HMMSEARCH_OPTION} && $args{$OUTPUT_OPTION})))
    {
	&help();
	exit;
    }

    my $input_extension_to_use = $args{$EXTENSION_OPTION} || $DEFAULT_INPUT_FASTA_EXTENSION;
    my $input_label_to_use = $args{$INPUTLABEL_OPTION} || "";
    my $hmmsearch_label_to_use = $args{$HMMSEARCHLABEL_OPTION} || "";
    
    my %input_genes = ();
    
    opendir(INPUT_DIR, $args{$INPUT_OPTION}) || die "ERROR: could not open directory '$args{$INPUT_OPTION}' for read";

    foreach my $file (readdir(INPUT_DIR))
    {
	if ($file =~ /(.*?)\Q$input_extension_to_use\E$/o)
	{
	    $input_genes{$1} = $args{$INPUT_OPTION} . $DIRECTORY_DELIMITER . $file;
	}
    }

    closedir INPUT_DIR || die "ERROR: could not close directory '$args{$INPUT_OPTION}' after read";

    my %hmmsearch_genes = ();
    
    opendir(HMMSEARCH_DIR, $args{$HMMSEARCH_OPTION}) || die "ERROR: could not open directory '$args{$HMMSEARCH_OPTION}' for read";

    foreach my $file (readdir(HMMSEARCH_DIR))
    {
	if ($file =~ /(.*?)\Q$OUTPUT_FASTA_EXTENSION\E$/o)
	{
	    if (not defined $input_genes{$1})
	    {
		die "ERROR: hmmsearch result gene '$1' in file '$file' does not have a corresponding file in " .
		    "'-$args{$INPUT_OPTION}'";
	    }

	    $hmmsearch_genes{$1} = $args{$HMMSEARCH_OPTION} . $DIRECTORY_DELIMITER . $file;
	}
    }

    closedir HMMSEARCH_DIR || die "ERROR: could not close directory '$args{$HMMSEARCH_OPTION}' after read";

    # process genes in sorted order (case insensitive), to make it easy to follow progress
    foreach my $gene_name (sort { lc($a) cmp lc($b) } keys %input_genes)
    {
	print STDOUT "--- $gene_name ---\n";

	my $output_fasta_file = $args{$OUTPUT_OPTION} . $DIRECTORY_DELIMITER . $gene_name . $OUTPUT_FASTA_EXTENSION;

	if (not $args{$TEST_OPTION})
	{
	    open(OUTPUT, ">", $output_fasta_file) || die "ERROR: could not open file '$output_fasta_file' for write";
	}

	open(INPUT, $input_genes{$gene_name}) || die "ERROR: could not open file '$input_genes{$gene_name}' for read";

	if (not $args{$TEST_OPTION})
	{
	    while (<INPUT>)
	    {
		if (/^>(.*)/)
		{
		    print OUTPUT ">" . $input_label_to_use . $1 . "\n";
		}
		else
		{
		    print OUTPUT $_;
		}
	    }
	}
	
	close INPUT || die "ERROR: could not close file '$input_genes{$gene_name}' after read";

	if (defined $hmmsearch_genes{$gene_name})
	{
	    open(HMMSEARCH, $hmmsearch_genes{$gene_name}) || die "ERROR: could not open file " .
		"'$hmmsearch_genes{$gene_name}' for read";
	    
	    if (not $args{$TEST_OPTION})
	    {
		while (<HMMSEARCH>)
		{
		    if (/^>(.*)/)
		    {
			print OUTPUT ">" . $hmmsearch_label_to_use . $1 . "\n";
		    }
		    else
		    {
			print OUTPUT $_;
		    }
		}
	    }
	    
	    close HMMSEARCH || die "ERROR: could not close file '$hmmsearch_genes{$gene_name}' after read";
	}
	else
	{
	    print STDERR "WARNING: input gene '$gene_name' in file '$input_genes{$gene_name}' does not have a " .
		"corresponding file in '-$args{$HMMSEARCH_OPTION}'\n";
	}

	if (not $args{$TEST_OPTION})
	{
	    close OUTPUT || die "ERROR: could not close file '$output_fasta_file' after write";
	}
    }
}

sub help
{
    my $HELP = <<HELP;
Syntax: $0 -$INPUT_OPTION <dir> -$HMMSEARCH_OPTION <dir> -$OUTPUT_OPTION <dir> [-$INPUTLABEL_OPTION <label>] [-$HMMSEARCHLABEL_OPTION <label>] [-$EXTENSION_OPTION <ext>] [-$TEST_OPTION]

Combine input FASTA files in directory '-$INPUT_OPTION', one per gene,
with corresponding results of hmmsearch in directory
'-$HMMSEARCH_OPTION'.

Overwrites existing files in output directory.

Extension for output files: $OUTPUT_FASTA_EXTENSION

    -$HELP_OPTION : print this message
    -$INPUT_OPTION : directory of (un-aligned) FASTA files containing source sequences
    -$HMMSEARCH_OPTION : directory of FASTA files with hmmsearch results
    -$OUTPUT_OPTION : output directory
    -$INPUTLABEL_OPTION : optional text to prepend to FASTA record names from input
                  directory (e.g. 'ORIG_')
    -$HMMSEARCHLABEL_OPTION : optional text to prepend to FASTA record names from
                      hmmsearch directory (e.g. 'ADDED_')
    -$EXTENSION_OPTION : extension for files in '-$INPUT_OPTION' directory (default $DEFAULT_INPUT_FASTA_EXTENSION)
    -$TEST_OPTION : do not launch commands or write files, only print what would have run
   
HELP

    print STDERR $HELP;
}

&main();
