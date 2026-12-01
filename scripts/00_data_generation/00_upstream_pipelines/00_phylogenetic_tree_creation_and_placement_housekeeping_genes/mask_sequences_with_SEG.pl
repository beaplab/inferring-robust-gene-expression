#!/usr/bin/env perl

use warnings;
use strict;

# core Perl modules
use IPC::Run;

# in order to search for modules in the directory where this script is located
use File::Basename;
use Cwd;
use lib dirname (&Cwd::abs_path(__FILE__));

# modules in this distribution
use GetOptions;
use Constants qw ($DIRECTORY_DELIMITER $SEGMASKER_EXECUTABLE_PATH @SEGMASKER_ARGUMENTS $SEGMASKER_OUTPUT_EXTENSION
                  $DEFAULT_INPUT_FASTA_EXTENSION);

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
    
    # process files in sorted order (case insensitive), to make it easy to follow progress
    foreach my $file (sort { lc($a) cmp lc($b) } @files)
    {
	if ($file =~ /(.*?)\Q$extension_to_use\E$/o)
	{
	    print STDOUT "--- $1 ---\n";
	    
	    my $input_file = $args{$INPUT_OPTION} . $DIRECTORY_DELIMITER . $file;
	    my $output_masked_file = $args{$OUTPUT_OPTION} . $DIRECTORY_DELIMITER . $1 . $SEGMASKER_OUTPUT_EXTENSION;

	    if (-e $output_masked_file && (not -z $output_masked_file) && (not $args{$FORCE_OPTION}))
	    {
		print STDOUT "Skipping '$file', output file '$output_masked_file' already exists\n";

		next;
	    }

	    my @mask_command = ($SEGMASKER_EXECUTABLE_PATH,
				"-in", $input_file,
				"-out", $output_masked_file,
				@SEGMASKER_ARGUMENTS);
				
	    my $mask_command = join(" ", @mask_command);
	    
	    print STDOUT "$mask_command\n";
	    
	    if (not $args{$TEST_OPTION})
	    {
		&IPC::Run::run(\@mask_command) || die "ERROR: could not run '$mask_command': $?";
	    }
	}
    }
}

sub help
{
    my $HELP = <<HELP;
Syntax: $0 -$INPUT_OPTION <dir> -$OUTPUT_OPTION <dir> [-$EXTENSION_OPTION <ext>] [-$FORCE_OPTION] [-$TEST_OPTION]

Mask a set of protein sequences in the directory '-$INPUT_OPTION' using SEG.

SEG arguments: @SEGMASKER_ARGUMENTS

SEG executable path: $SEGMASKER_EXECUTABLE_PATH

Extension for output files: $SEGMASKER_OUTPUT_EXTENSION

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
