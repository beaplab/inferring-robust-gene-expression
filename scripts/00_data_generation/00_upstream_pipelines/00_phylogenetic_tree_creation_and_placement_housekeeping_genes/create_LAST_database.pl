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
use Constants qw ($DIRECTORY_DELIMITER $DEFAULT_INPUT_FASTA_EXTENSION $OUTPUT_FASTA_EXTENSION
                  $FASTA_HEADER_TAXON_NAME_DELIMITER $LASTDB_EXECUTABLE_PATH @LASTDB_ARGUMENTS);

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
    
    if (-e $args{$OUTPUT_OPTION} && (not -z $args{$OUTPUT_OPTION}) && (not $args{$FORCE_OPTION}))
    {
	print STDERR "WARNING: Will not create or format '$args{$OUTPUT_OPTION}', file already exists and '-$FORCE_OPTION' " .
	    "not specified\n";

	exit;
    }
    
    if (not $args{$TEST_OPTION})
    {
	open(OUTPUT, ">", $args{$OUTPUT_OPTION}) || die "ERROR: could not open file '$args{$OUTPUT_OPTION}' for write";
    }
    
    opendir(INPUT_DIR, $args{$INPUT_OPTION}) || die "ERROR: could not open directory '$args{$INPUT_OPTION}' for read";

    my @files = readdir(INPUT_DIR);
    
    closedir INPUT_DIR || die "ERROR: could not close directory '$args{$INPUT_OPTION}' after read";

    my $files_combined = 0;

    # process files in sorted order (case insensitive)
    foreach my $file (sort { lc($a) cmp lc($b) } @files)
    {
	if ($file =~ /(.*?)\Q$extension_to_use\E$/o)
	{
	    my $gene_name = $1;
	    
	    my $input_file = $args{$INPUT_OPTION} . $DIRECTORY_DELIMITER . $file;

	    open(INPUT, $input_file) || die "ERROR: could not open file '$input_file' for read";

	    while (<INPUT>)
	    {
		chomp;

		if (/^>(.*)/)
		{
		    if (not $args{$TEST_OPTION})
		    {
			print OUTPUT ">" . $gene_name . $FASTA_HEADER_TAXON_NAME_DELIMITER . $1 . "\n";
		    }
		}
		else
		{
		    if (not $args{$TEST_OPTION})
		    {
			print OUTPUT $_ . "\n";
		    }
		}
	    }

	    close INPUT || die "ERROR: could not close file '$input_file' after read";

	    $files_combined++;
	}
    }

    if (not $args{$TEST_OPTION})
    {
	close OUTPUT || die "ERROR: could not close file '$args{$OUTPUT_OPTION}' after write";
    }
    
    print STDOUT "combined $files_combined " . ($args{$EXTENSION_OPTION} || $DEFAULT_INPUT_FASTA_EXTENSION) . " files\n";

    # determine database name from output file path
    my @directory_tokens = split($DIRECTORY_DELIMITER, $args{$OUTPUT_OPTION});
    
    my $file_name = pop @directory_tokens;
    
    my @file_name_tokens = split(/\./, $file_name);
    
    pop @file_name_tokens;
    
    my $database_name = join(".", @file_name_tokens);

    my @lastdb_command = ($LASTDB_EXECUTABLE_PATH,
			  @LASTDB_ARGUMENTS,
			  $database_name,
			  $file_name
			  );
    
    my $lastdb_command = join(" ", @lastdb_command);
    
    # change directory to the directory containing -$OUTPUT_OPTION, so that the lastdb output files will be written there
    my $output_directory = join($DIRECTORY_DELIMITER, @directory_tokens);

    if ($output_directory)
    {
	print STDOUT "cd $output_directory\n";

	chdir $output_directory || die "ERROR: could not change directory to '$output_directory'";
    }

    print STDOUT "$lastdb_command\n";
    
    if (not $args{$TEST_OPTION})
    {
	&IPC::Run::run(\@lastdb_command) || die "ERROR: could not run '$lastdb_command': $?";
    }
}

sub help
{
    my $HELP = <<HELP;
Syntax: $0 -$INPUT_OPTION <dir> -$OUTPUT_OPTION <FASTA> [-$EXTENSION_OPTION <ext>] [-$FORCE_OPTION] [-$TEST_OPTION]
    
Combine a directory of soft-masked protein FASTA files into a single
file, prepending the name of each individual file to each record from
the file (followed by '$FASTA_HEADER_TAXON_NAME_DELIMITER').

Format the resulting file with lastdb (using soft masking).

lastdb executable: $LASTDB_EXECUTABLE_PATH
lastdb arguments: @LASTDB_ARGUMENTS
    
    -$HELP_OPTION : print this message
    -$INPUT_OPTION : input directory
    -$OUTPUT_OPTION : output FASTA file
    -$EXTENSION_OPTION : extension for input files (default $DEFAULT_INPUT_FASTA_EXTENSION)
    -$FORCE_OPTION : run even if previous output files exist
    -$TEST_OPTION : do not launch commands or write files, only print what would have run

HELP

    print STDERR $HELP;
}

&main();
