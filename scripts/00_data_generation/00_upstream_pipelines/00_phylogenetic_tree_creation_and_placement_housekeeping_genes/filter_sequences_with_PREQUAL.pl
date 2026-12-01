#!/usr/bin/env perl

use warnings;
use strict;

# core Perl modules
use IPC::Run;
use File::Copy;

# in order to search for modules in the directory where this script is located
use File::Basename;
use Cwd;
use lib dirname (&Cwd::abs_path(__FILE__));

# modules in this distribution
use GetOptions;
use Constants qw ($DIRECTORY_DELIMITER $TEMPORARY_DIRECTORY $PREQUAL_EXECUTABLE_PATH @PREQUAL_ARGUMENTS $PREQUAL_OUTPUT_EXTENSION
                  $PREQUAL_TEMPORARY_OUTPUT_EXTENSION $PREQUAL_ILLEGAL_CHARACTERS $DEFAULT_INPUT_FASTA_EXTENSION);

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

    my %files_to_process = ();

    # if $INPUT_OPTION is a directory, then make a list of files to process; otherwise, run on the specified file
    if (-d $args{$INPUT_OPTION})
    {
	opendir(INPUT_DIR, $args{$INPUT_OPTION}) || die "ERROR: could not open directory '$args{$INPUT_OPTION}' for read";
	
	foreach my $file (readdir(INPUT_DIR))
	{
	    if ($file =~ /(.*?)\Q$extension_to_use\E$/o)
	    {
		my $file_basename = $1;
		
		$files_to_process{$file_basename} = $args{$INPUT_OPTION} . $DIRECTORY_DELIMITER . $file;
	    }
	}
	
	closedir INPUT_DIR || die "ERROR: could not close directory '$args{$INPUT_OPTION}' after read";
    }
    else
    {
	my @directory_tokens = split($DIRECTORY_DELIMITER, $args{$INPUT_OPTION});

	my $file_basename = pop @directory_tokens;
	
	if ($file_basename =~ /(.*?)\Q$extension_to_use\E$/o)
	{
	    $file_basename = $1;
	}
	
	$files_to_process{$file_basename} = $args{$INPUT_OPTION};
    }
    
    # process files in sorted order (case insensitive), to make it easy to follow progress
    foreach my $file_basename (sort { lc($a) cmp lc($b) } keys %files_to_process)
    {
	print STDOUT "--- $file_basename ---\n";
	    
	my $output_filtered_file = $args{$OUTPUT_OPTION} . $DIRECTORY_DELIMITER . $file_basename . $PREQUAL_OUTPUT_EXTENSION;
	
	if (-e $output_filtered_file && (not -z $output_filtered_file) && (not $args{$FORCE_OPTION}))
	{
	    print STDOUT "Skipping, output file '$output_filtered_file' already exists\n";
	    
	    next;
	}

	# write to a temporary file, removing illegal characters in the sequence
	my $prequal_input_file = $TEMPORARY_DIRECTORY . $DIRECTORY_DELIMITER . $file_basename . $extension_to_use;

	open(INPUT, $files_to_process{$file_basename}) || die "ERROR: could not open file '$files_to_process{$file_basename}' " .
	    "for read";

	if (not $args{$TEST_OPTION})
	{
	    open(PREQUAL_INPUT, ">", $prequal_input_file) || die "ERROR: could not open file '$prequal_input_file' for write";
	    
	    while (<INPUT>)
	    {
		if (not /^>/)
		{
		    s/[$PREQUAL_ILLEGAL_CHARACTERS]//og;
		}
		
		print PREQUAL_INPUT $_;
	    }
	    
	    close PREQUAL_INPUT || die "ERROR: could not open file '$prequal_input_file' after write";
	}

	close INPUT || die "ERROR: could not close file '$files_to_process{$file_basename}' after read";

	# run PREQUAL
	my @prequal_command = ($PREQUAL_EXECUTABLE_PATH,
			       @PREQUAL_ARGUMENTS,
			       $prequal_input_file);
	
	my $prequal_command = join(" ", @prequal_command);
	
	print STDOUT "$prequal_command\n";
	
	if (not $args{$TEST_OPTION})
	{
	    &IPC::Run::run(\@prequal_command) || die "ERROR: could not run '$prequal_command': $?";
	    
	    my $temporary_output_file = $prequal_input_file . $PREQUAL_TEMPORARY_OUTPUT_EXTENSION;
	    
	    # move PREQUAL output file to destination directory, with appropriate output extension
	    &File::Copy::move($temporary_output_file, $output_filtered_file) || die "ERROR: could not move " .
		"'$temporary_output_file' to '$output_filtered_file': $!";
	}
    }
}

sub help
{
    my $HELP = <<HELP;
Syntax: $0 -$INPUT_OPTION <file or dir> -$OUTPUT_OPTION <dir> [-$EXTENSION_OPTION <ext>] [-$FORCE_OPTION] [-$TEST_OPTION]

Prefilter a single input sequence file, or a set of protein sequences
in a directory using PREQUAL. Begins by writing each sequence to a
temporary file while removing characters considered illegal by PREQUAL
($PREQUAL_ILLEGAL_CHARACTERS).

PREQUAL arguments: @PREQUAL_ARGUMENTS

PREQUAL executable path: $PREQUAL_EXECUTABLE_PATH

Extension for output files: $PREQUAL_OUTPUT_EXTENSION

Writes intermediate input/output files to: $TEMPORARY_DIRECTORY

    -$HELP_OPTION : print this message
    -$INPUT_OPTION : input file or directory
    -$OUTPUT_OPTION : output directory
    -$EXTENSION_OPTION : if '-$INPUT_OPTION' is a directory, extension for input files (default $DEFAULT_INPUT_FASTA_EXTENSION)
    -$FORCE_OPTION : run even if previous output files exist
    -$TEST_OPTION : do not launch commands or write files, only print what would have run
   
HELP

    print STDERR $HELP;
}

&main();
