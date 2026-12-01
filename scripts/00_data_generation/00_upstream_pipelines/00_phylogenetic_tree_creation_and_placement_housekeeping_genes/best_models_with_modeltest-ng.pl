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
use Constants qw ($DIRECTORY_DELIMITER $DEFAULT_INPUT_FASTA_EXTENSION $GENE_NAME_COLUMN
                  $MODELTESTNG_EXECUTABLE_PATH $MODELTESTNG_RESULTS_EXTENSION
                  @MODELTESTNG_OTHER_OUTPUT_EXTENSIONS $MODELTESTNG_OUTPUT_EXTENSION
                  @MODELTESTNG_ARGUMENTS $MODELTESTNG_DEFAULT_THREADS);

# names of command line options
my $HELP_OPTION = 'help';
my $INPUT_OPTION = 'input';
my $OUTPUT_OPTION = 'output';
my $SUMMARY_OPTION = 'summary';
my $THREADS_OPTION = 'threads';
my $EXTENSION_OPTION = 'extension';
my $LIMIT_OPTION = 'limit';
my $FORCE_OPTION = 'force';
my $TEST_OPTION = 'test';

# types for command line options; see 'Getopt::Long' Perl documentation for information on option types
my %OPTION_TYPES = ($HELP_OPTION => '',
		    $INPUT_OPTION => '=s',
		    $OUTPUT_OPTION => '=s',
		    $SUMMARY_OPTION => '=s',
		    $THREADS_OPTION => '=i',
		    $EXTENSION_OPTION => '=s',
		    $LIMIT_OPTION => '=i',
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
    my $threads_to_use = $args{$THREADS_OPTION} || $MODELTESTNG_DEFAULT_THREADS;
    
    my $job_counter = 0;

    opendir(INPUT_DIR, $args{$INPUT_OPTION}) || die "ERROR: could not open directory '$args{$INPUT_OPTION}' for read";

    my @files = readdir(INPUT_DIR);
    
    closedir INPUT_DIR || die "ERROR: could not close directory '$args{$INPUT_OPTION}' after read";

    # keep track of output files in order to parse them sequentially after running modeltest,
    # if requested
    my %output_files = ();
    
    # process files in sorted order (case insensitive), to make it easy to follow progress
    foreach my $file (sort { lc($a) cmp lc($b) } @files)
    {
	if ($file =~ /(.*?)\Q$extension_to_use\E$/o)
	{
	    my $input_file_basename = $1;

	    print STDOUT "--- $input_file_basename ---\n";

	    my $input_file = $args{$INPUT_OPTION} . $DIRECTORY_DELIMITER . $file;
	    my $linked_input_file = $args{$OUTPUT_OPTION} . $DIRECTORY_DELIMITER . $file;
	    my $output_file_base_path = $args{$OUTPUT_OPTION} . $DIRECTORY_DELIMITER . $input_file_basename .
		$MODELTESTNG_OUTPUT_EXTENSION;
	    my $output_file = $output_file_base_path . $MODELTESTNG_RESULTS_EXTENSION;

	    $output_files{$input_file_basename} = $output_file;
	    
	    if (-e $output_file && (not -z $output_file))
	    {
		if ($args{$FORCE_OPTION})
		{
		    foreach my $extension ($MODELTESTNG_RESULTS_EXTENSION, @MODELTESTNG_OTHER_OUTPUT_EXTENSIONS)
		    {
			my $file_to_remove = $output_file_base_path . $extension;

			if (-e $file_to_remove)
			{
			    print STDOUT "rm $file_to_remove\n";

			    if (not $args{$TEST_OPTION})
			    {
				unlink $file_to_remove || die "ERROR: could not remove file '$file_to_remove': $!";
			    }
			}
		    }
		}
		else
		{
		    print STDOUT "Skipping ModelTest-NG run, output file '$output_file' exists\n";
		    
		    next;
		}
	    }
		
	    if (not -l $linked_input_file)
	    {
		my @link_command = ("ln", "-s", &Cwd::abs_path($input_file), $linked_input_file);
		my $link_command = join(" ", @link_command);
		
		print STDOUT "$link_command\n";
		
		if (not $args{$TEST_OPTION})
		{
		    &IPC::Run::run(\@link_command) || die "ERROR: could not run '$link_command': $?";
		}
	    }

	    my @modeltestng_command = ($MODELTESTNG_EXECUTABLE_PATH,
				       @MODELTESTNG_ARGUMENTS,
				       "--input", $linked_input_file,
				       "--output", $output_file_base_path,
				       "--processes", $threads_to_use);
	    
	    my $modeltestng_command = join(" ", @modeltestng_command);
	    
	    $job_counter++;

	    print STDOUT "$modeltestng_command\n";

	    if (not $args{$TEST_OPTION})
	    {
		&IPC::Run::run(\@modeltestng_command) || die "ERROR: could not run '$modeltestng_command': $?";
	    }

	    if ($args{$LIMIT_OPTION} && $job_counter >= $args{$LIMIT_OPTION})
	    {
		last;
	    }
	}
    }

    if ($args{$SUMMARY_OPTION})
    {
	print STDOUT "\nSummarizing best model information for " . scalar(keys %output_files) . " alignments\n";
	
	my %criteria = ();
	my %best_models = ();

	foreach my $input_file_basename (keys %output_files)
	{
	    my $output_file = $output_files{$input_file_basename};
	    
	    open(INPUT, $output_file) || die "ERROR: could not open file '$output_file' for read";

	    my $current_criterion = "";

	    while (<INPUT>)
	    {
		chomp;
		
		if (/^Best model according to (.*)/)
		{
		    $current_criterion = $1;

		    $criteria{$current_criterion} = 1;
		}
		elsif (/^Model:\s+(.*)/)
		{
		    if (not $current_criterion)
		    {
			die "ERROR: in '$output_file', found model result line '$_' not preceded by type of criterion";
		    }

		    $best_models{$input_file_basename}->{$current_criterion} = $1;

		    $current_criterion = "";
		}
	    }

	    close INPUT || die "ERROR: could not close file '$output_file' after read";
	}
	
	my @criteria = sort { lc($a) cmp lc($b) } keys %criteria;
	
	open(SUMMARY, ">", $args{$SUMMARY_OPTION}) || die "ERROR: could not open file '$args{$SUMMARY_OPTION}' for write";

	print SUMMARY join("\t", ($GENE_NAME_COLUMN, @criteria)) . "\n";

	foreach my $input_file_basename (sort { lc($a) cmp lc($b) } keys %best_models)
	{
	    print SUMMARY $input_file_basename;

	    foreach my $criterion (@criteria)
	    {
		print SUMMARY "\t" . $best_models{$input_file_basename}->{$criterion} || "";
	    }

	    print SUMMARY "\n";
	}
	
	close SUMMARY || die "ERROR: could not close file '$args{$SUMMARY_OPTION}' after write";
    }
}

sub help
{
    my $HELP = <<HELP;
Syntax: $0 -$INPUT_OPTION <dir> -$OUTPUT_OPTION <dir> [-$SUMMARY_OPTION <txt>] [-$THREADS_OPTION <int>] [-$EXTENSION_OPTION <ext>] [-$LIMIT_OPTION <jobs>] [-$FORCE_OPTION] [-$TEST_OPTION]

Launch ModelTest-NG on a set of alignments in '-$INPUT_OPTION'.

ModelTest-NG executable: $MODELTESTNG_EXECUTABLE_PATH

    -$HELP_OPTION : print this message
    -$INPUT_OPTION : input directory with alignments
    -$OUTPUT_OPTION : output directory
    -$SUMMARY_OPTION : optional single tab-delimited text file with best models for each input file according to each criterion
    -$THREADS_OPTION : number of threads per ModelTest-NG run (default $MODELTESTNG_DEFAULT_THREADS)
    -$EXTENSION_OPTION : extension for alignment files (default $DEFAULT_INPUT_FASTA_EXTENSION)
    -$LIMIT_OPTION : only launch this many jobs
    -$FORCE_OPTION : force re-running ModelTest-NG even if previous run exists (default resumes previous run)
    -$TEST_OPTION : do not launch commands or write files, only print what would have run

HELP

    print STDERR $HELP;
}

&main();
