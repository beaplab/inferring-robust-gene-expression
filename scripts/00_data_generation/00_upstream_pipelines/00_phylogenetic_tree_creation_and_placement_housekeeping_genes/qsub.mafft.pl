#!/usr/bin/env perl

use warnings;
use strict;

# in order to search for modules in the directory where this script is located
use File::Basename;
use Cwd;
use lib dirname (&Cwd::abs_path(__FILE__));

# modules in this distribution
use GetOptions;
use Qsub;
use Constants qw ($DIRECTORY_DELIMITER $QSUB_DEFAULT_QUEUE_NAME $DEFAULT_INPUT_FASTA_EXTENSION $QSUB_EXECUTABLE_PATH
                  $MAFFT_EXECUTABLE_PATH $MAFFT_PROGRESS_LOG_FILE_EXTENSION
                  @MAFFT_ARGUMENTS $MAFFT_DEFAULT_THREADS $MAFFT_OUTPUT_EXTENSION);

# names of command line options
my $HELP_OPTION = 'help';
my $INPUT_OPTION = 'input';
my $OUTPUT_OPTION = 'output';
my $THREADS_OPTION = 'threads';
my $EXTENSION_OPTION = 'extension';
my $QUEUE_OPTION = 'queue';
my $LIMIT_OPTION = 'limit';
my $FORCE_OPTION = 'force';
my $TEST_OPTION = 'test';

# types for command line options; see 'Getopt::Long' Perl documentation for information on option types
my %OPTION_TYPES = ($HELP_OPTION => '',
		    $INPUT_OPTION => '=s',
		    $OUTPUT_OPTION => '=s',
		    $THREADS_OPTION => '=s',
		    $EXTENSION_OPTION => '=s',
		    $QUEUE_OPTION => '=s',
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

    my $threads_to_use = $args{$THREADS_OPTION} || $MAFFT_DEFAULT_THREADS;
    my $extension_to_use = $args{$EXTENSION_OPTION} || $DEFAULT_INPUT_FASTA_EXTENSION;
    my $queue_to_use = $args{$QUEUE_OPTION} || $QSUB_DEFAULT_QUEUE_NAME;

    my %jobs_on_cluster = &Qsub::get_jobs_on_cluster($args{$TEST_OPTION} || 0);
    
    my $script_unique_id = &Qsub::generate_unique_id();
    my $job_counter = 0;

    opendir(INPUT_DIR, $args{$INPUT_OPTION}) || die "ERROR: could not open directory '$args{$INPUT_OPTION}' for read";

    my @files = readdir(INPUT_DIR);
    
    closedir INPUT_DIR || die "ERROR: could not close directory '$args{$INPUT_OPTION}' after read";

    # process files in sorted order (case insensitive), to make it easy to follow progress
    foreach my $file (sort { lc($a) cmp lc($b) } @files)
    {
	if ($file =~ /(.*?)\Q$extension_to_use\E$/o)
	{
	    my $input_file_basename = $1;

	    print STDOUT "--- $input_file_basename ---\n";

	    my $input_file = $args{$INPUT_OPTION} . $DIRECTORY_DELIMITER . $file;
	    my $log_file = $args{$OUTPUT_OPTION} . $DIRECTORY_DELIMITER . $1 . $MAFFT_PROGRESS_LOG_FILE_EXTENSION;
	    my $output_file = $args{$OUTPUT_OPTION} . $DIRECTORY_DELIMITER . $1 . $MAFFT_OUTPUT_EXTENSION;

	    if (-e $output_file && (not -z $output_file) && (not $args{$FORCE_OPTION}))
	    {
		print STDOUT "Skipping, output alignment file '$output_file' exists\n";

		next;
	    }

	    my @mafft_command = ($MAFFT_EXECUTABLE_PATH, "--thread", $threads_to_use,
				 @MAFFT_ARGUMENTS, "--progress", &Cwd::abs_path($log_file),
				 &Cwd::abs_path($input_file), ">", &Cwd::abs_path($output_file));

	    my $mafft_command = join(" ", @mafft_command);
	    
	    my $job_name = "mft" . $input_file_basename;
	    
	    if (defined $jobs_on_cluster{$job_name})
	    {
		print STDOUT "Skipping, job '$job_name' already on queue\n";

		next;
	    }

	    my $job_unique_id = $script_unique_id . "." . $job_counter;

	    $job_counter++;

	    print STDOUT "qsub $mafft_command\n";
	    
	    # launch with qsub
	    &Qsub::submit_job($job_unique_id, $mafft_command, $queue_to_use, $job_name, 0,
		$threads_to_use, 0, $args{$TEST_OPTION});

	    if ($args{$LIMIT_OPTION} && $job_counter >= $args{$LIMIT_OPTION})
	    {
		last;
	    }
	}
    }

    print STDOUT "$job_counter job(s) launched\n";
}

sub help
{
    my $HELP = <<HELP;
Syntax: $0 -$INPUT_OPTION <dir> -$OUTPUT_OPTION <dir> [-$THREADS_OPTION <int>] [-$EXTENSION_OPTION <ext>] [-$QUEUE_OPTION <queue>] [-$LIMIT_OPTION <int>] [-$FORCE_OPTION] [-$TEST_OPTION]

Launch MAFFT on a set of sequences in '-$INPUT_OPTION' via
qsub. Output resulting alignments to '-$OUTPUT_OPTION'.

MAFFT arguments: @MAFFT_ARGUMENTS

Qsub executable path: $QSUB_EXECUTABLE_PATH
MAFFT executable path: $MAFFT_EXECUTABLE_PATH

Output extension: $MAFFT_OUTPUT_EXTENSION

    -$HELP_OPTION : print this message
    -$INPUT_OPTION : input directory with FASTA files
    -$OUTPUT_OPTION : output directory for alignments
    -$THREADS_OPTION : number of threads per MAFFT run (default $MAFFT_DEFAULT_THREADS)
    -$EXTENSION_OPTION : extension for input FASTA files (default $DEFAULT_INPUT_FASTA_EXTENSION)
    -$QUEUE_OPTION : queue for qsub submission (default $QSUB_DEFAULT_QUEUE_NAME)
    -$LIMIT_OPTION : only launch this many jobs
    -$FORCE_OPTION : force re-running mafft even if previous alignment exists
    -$TEST_OPTION : do not launch commands or write files, only print what would have run
   
HELP

    print STDERR $HELP;
}

&main();
