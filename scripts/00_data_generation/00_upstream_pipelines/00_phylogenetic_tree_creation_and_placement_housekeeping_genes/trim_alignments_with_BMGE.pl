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
use Constants qw ($DIRECTORY_DELIMITER $JAVA_EXECUTABLE_PATH $BMGE_JAR_FILE_PATH @BMGE_ARGUMENTS $BMGE_OUTPUT_EXTENSION
                  $JAVA_EXECUTABLE_PATH $DEFAULT_INPUT_FASTA_EXTENSION);

# names of command line options
my $HELP_OPTION = 'help';
my $INPUT_OPTION = 'input';
my $OUTPUT_OPTION = 'output';
my $EXTENSION_OPTION = 'extension';
my $FORCE_OPTION = 'force';
my $LIMIT_OPTION = 'limit';
my $TEST_OPTION = 'test';

# types for command line options; see 'Getopt::Long' Perl documentation for information on option types
my %OPTION_TYPES = ($HELP_OPTION => '',
		    $INPUT_OPTION => '=s',
		    $OUTPUT_OPTION => '=s',
		    $EXTENSION_OPTION => '=s',
		    $FORCE_OPTION => '!',
		    $LIMIT_OPTION => '!',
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

    my $alignments_trimmed = 0;
    
    # process files in sorted order (case insensitive), to make it easy to follow progress
    foreach my $file (sort { lc($a) cmp lc($b) } @files)
    {
	if ($file =~ /(.*?)\Q$extension_to_use\E$/o)
	{
	    print STDOUT "--- $1 ---\n";
	    
	    my $input_file = $args{$INPUT_OPTION} . $DIRECTORY_DELIMITER . $file;
	    my $output_trimmed_file = $args{$OUTPUT_OPTION} . $DIRECTORY_DELIMITER . $1 . $BMGE_OUTPUT_EXTENSION;

	    if (-e $output_trimmed_file && (not -z $output_trimmed_file) && (not $args{$FORCE_OPTION}))
	    {
		print STDOUT "Skipping '$file', output file '$output_trimmed_file' already exists\n";

		next;
	    }

	    my @trim_command = ($JAVA_EXECUTABLE_PATH, "-jar", $BMGE_JAR_FILE_PATH,
				"-i", $input_file,
				"-of", $output_trimmed_file,
				@BMGE_ARGUMENTS);
				
	    my $trim_command = join(" ", @trim_command);
	    
	    print STDOUT "$trim_command\n";
	    
	    if (not $args{$TEST_OPTION})
	    {
		&IPC::Run::run(\@trim_command) || die "ERROR: could not run '$trim_command': $?";
	    }

	    $alignments_trimmed++;

	    if ($args{$LIMIT_OPTION} && $alignments_trimmed == $args{$LIMIT_OPTION})
	    {
		last;
	    }
	}
    }
}

sub help
{
    my $HELP = <<HELP;
Syntax: $0 -$INPUT_OPTION <dir> -$OUTPUT_OPTION <dir> [-$EXTENSION_OPTION <ext>] [-$FORCE_OPTION] [-$LIMIT_OPTION <int>] [-$TEST_OPTION]

Trim a set of protein sequence alignments in the directory
'-$INPUT_OPTION' using BMGE.

BMGE parameters: @BMGE_ARGUMENTS

Java executable path: $JAVA_EXECUTABLE_PATH
BMGE JAR file path: $BMGE_JAR_FILE_PATH

Extension for output files: $BMGE_OUTPUT_EXTENSION

    -$HELP_OPTION : print this message
    -$INPUT_OPTION : input directory
    -$OUTPUT_OPTION : output directory
    -$EXTENSION_OPTION : extension for input files (default $DEFAULT_INPUT_FASTA_EXTENSION)
    -$FORCE_OPTION : run even if previous output files exist
    -$LIMIT_OPTION : only trim this many alignments
    -$TEST_OPTION : do not launch commands or write files, only print what would have run
   
HELP

    print STDERR $HELP;
}

&main();
