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
use Qsub;
use Constants qw ($DIRECTORY_DELIMITER $QSUB_DEFAULT_QUEUE_NAME $GAPPA_EXECUTABLE_PATH $GAPPA_CHUNKIFY_DEFAULT_CHUNK_SIZE
                  $GAPPA_CHUNK_FILE_PREFIX $GAPPA_DEFAULT_THREADS $GAPPA_ABUNDANCES_PREFIX $GAPPA_ABUNDANCES_EXTENSION
                  $DEFAULT_INPUT_FASTA_EXTENSION $OUTPUT_FASTA_EXTENSION $GZIP_FILE_EXTENSION);

# names of command line options
my $HELP_OPTION = 'help';
my $INPUT_OPTION = 'input';
my $CHUNKS_OPTION = 'chunks';
my $ABUNDANCES_OPTION = 'abundances';
my $SIZE_OPTION = 'size';
my $THREADS_OPTION = 'threads';
my $LOCAL_OPTION = 'local';
my $QUEUE_OPTION = 'queue';
my $LIMIT_OPTION = 'limit';
my $FORCE_OPTION = 'force';
my $TEST_OPTION = 'test';

# types for command line options; see 'Getopt::Long' Perl documentation for information on option types
my %OPTION_TYPES = ($HELP_OPTION => '',
		    $INPUT_OPTION => '=s',
		    $CHUNKS_OPTION => '=s',
		    $ABUNDANCES_OPTION => '=s',
		    $SIZE_OPTION => '=i',
		    $THREADS_OPTION => '=s',
		    $LOCAL_OPTION => '!',
		    $QUEUE_OPTION => '=s',
		    $LIMIT_OPTION => '=i',
		    $FORCE_OPTION => '!',
		    $TEST_OPTION => '!');

sub main 
{
    my %args = &GetOptions::get_options(\%OPTION_TYPES);

    if ($args{$HELP_OPTION} || (not ($args{$INPUT_OPTION} && $args{$CHUNKS_OPTION} && $args{$ABUNDANCES_OPTION})))
    {
	&help();
	exit;
    }

    foreach my $option ($INPUT_OPTION, $CHUNKS_OPTION, $ABUNDANCES_OPTION)
    {
	if (not -d $args{$option})
	{
	    die "ERROR: argument to '-$option', '$args{$option}' is not a directory";
	}
    }

    my $chunk_size = $args{$SIZE_OPTION} || $GAPPA_CHUNKIFY_DEFAULT_CHUNK_SIZE;
    my $threads_to_use = $args{$THREADS_OPTION} || $GAPPA_DEFAULT_THREADS;
    my $queue_to_use = $args{$QUEUE_OPTION} || $QSUB_DEFAULT_QUEUE_NAME;
    
    my %jobs_on_cluster;
    my $script_unique_id;

    if (not $args{$LOCAL_OPTION})
    {
	%jobs_on_cluster = &Qsub::get_jobs_on_cluster($args{$TEST_OPTION} || 0);
	$script_unique_id = &Qsub::generate_unique_id();
    }
    
    my $job_counter = 0;

    opendir(GENES_DIR, $args{$INPUT_OPTION}) || die "ERROR: could not open directory '$args{$INPUT_OPTION}' for read";

    my @gene_names = readdir(GENES_DIR);
    
    closedir GENES_DIR || die "ERROR: could not close directory '$args{$INPUT_OPTION}' after read";

    # process subdirectories in sorted order (case insensitive), to make it easy to follow progress
    foreach my $gene_name (sort { lc($a) cmp lc($b) } @gene_names)
    {
	my $input_directory = $args{$INPUT_OPTION} . $DIRECTORY_DELIMITER . $gene_name;
	
	if ((not -d $input_directory) || $gene_name eq "." || $gene_name eq "..")
	{
	    next;
	}
	
	print STDOUT "--- $gene_name ---\n";
	
	my $chunks_output_directory = $args{$CHUNKS_OPTION} . $DIRECTORY_DELIMITER . $gene_name;
	my $abundances_output_directory = $args{$ABUNDANCES_OPTION} . $DIRECTORY_DELIMITER . $gene_name;

	my @chunkify_command = ($GAPPA_EXECUTABLE_PATH,
				"prepare", "chunkify",
				"--threads", $threads_to_use,
				"--fasta-path", &Cwd::abs_path($input_directory),
				"--chunk-size", $chunk_size,
				"--chunks-out-dir", &Cwd::abs_path($chunks_output_directory),
				"--chunk-file-prefix", $GAPPA_CHUNK_FILE_PREFIX,
				"--abundances-out-dir", &Cwd::abs_path($abundances_output_directory),
				"--abundance-file-prefix", $GAPPA_ABUNDANCES_PREFIX);
	
	if (-d $chunks_output_directory || -d $abundances_output_directory)
	{
	    if (not $args{$FORCE_OPTION})
	    {
		# check that each expected output file in the directory exists and is non-zero size; there
		# should be one abundances output file for each file in the input directory
		opendir(INPUT_DIR, $input_directory) || die "ERROR: could not open directory '$input_directory' " .
		    "for read";
		
		my $missing_output_files = 0;
		
		foreach my $fasta_file (readdir(INPUT_DIR))
		{
		    if ($fasta_file =~ /^(.*?)\Q$DEFAULT_INPUT_FASTA_EXTENSION\E$/ ||
			$fasta_file =~ /^(.*?)\Q$DEFAULT_INPUT_FASTA_EXTENSION$GZIP_FILE_EXTENSION\E$/)
		    {
			my $output_file_path = $abundances_output_directory . $DIRECTORY_DELIMITER .
			    $GAPPA_ABUNDANCES_PREFIX . $1 . $GAPPA_ABUNDANCES_EXTENSION;
			
			if (((not -e $output_file_path) || -z $output_file_path) &&
			    ((not -e $output_file_path . $GZIP_FILE_EXTENSION) || -z $output_file_path . $GZIP_FILE_EXTENSION))
			{
			    $missing_output_files = 1;
			    
			    last;
			}
		    }
		}
		
		closedir INPUT_DIR || die "ERROR: could not close directory '$input_directory' after read";
		
		# check that there is at least one non-zero size chunk output file
		my $first_chunk_output_file = $chunks_output_directory . $DIRECTORY_DELIMITER .
		    $GAPPA_CHUNK_FILE_PREFIX . "0" . $OUTPUT_FASTA_EXTENSION;

		if ((((not -e $first_chunk_output_file) || -z $first_chunk_output_file) &&
		     ((not -e $first_chunk_output_file . $GZIP_FILE_EXTENSION) ||
		      -z $first_chunk_output_file . $GZIP_FILE_EXTENSION)))
		{
		    $missing_output_files = 1;
		}
		
		if (not $missing_output_files)
		{
		    print STDOUT "Output directory '$chunks_output_directory' exists and contains at least one chunk, " .
			"and '$abundances_output_directory' exists and contains appropriate non-zero size output files, " .
			"skipping\n";
		    
		    next;
		}
		else
		{
		    print STDOUT "Output directory '$chunks_output_directory' and/or '$abundances_output_directory' " .
			"exists, but some output files are missing or are zero size, re-running and overwriting existing " .
			"output\n";
		    
		    push(@chunkify_command, "--allow-file-overwriting");
		}
	    }
	    else
	    {
		print STDOUT "Output directory '$chunks_output_directory' and/or '$abundances_output_directory' exists, " .
		    "existing results will be overwritten\n";
		
		push(@chunkify_command, "--allow-file-overwriting");
	    }
	}
	else
	{
	    print STDOUT "mkdir $chunks_output_directory\n";
	    
	    if (not $args{$TEST_OPTION})
	    {
		mkdir $chunks_output_directory || die "ERROR: could not create directory '$chunks_output_directory'";
	    }

	    print STDOUT "mkdir $abundances_output_directory\n";
	    
	    if (not $args{$TEST_OPTION})
	    {
		mkdir $abundances_output_directory || die "ERROR: could not create directory '$abundances_output_directory'";
	    }
	}

	my $chunkify_command = join(" ", @chunkify_command);
	
	if (not $args{$LOCAL_OPTION})
	{
	    my $job_name = "gc" . $gene_name;
	    
	    if (defined $jobs_on_cluster{$job_name})
	    {
		print STDOUT "Skipping, job '$job_name' already on queue\n";
		
		next;
	    }
	    
	    my $job_unique_id = join(".", ($script_unique_id, $job_counter));
	    
	    $job_counter++;
	    
	    print STDOUT "qsub $chunkify_command\n";
	    
	    # launch with qsub
	    &Qsub::submit_job($job_unique_id, $chunkify_command, $queue_to_use, $job_name,
			      0, $threads_to_use, 0, $args{$TEST_OPTION});
	}
	else
	{
	    print STDOUT "$chunkify_command\n";

	    $job_counter++;

	    if (not $args{$TEST_OPTION})
	    {
		&IPC::Run::run(\@chunkify_command) || die "ERROR: could not run '$chunkify_command': $?";
	    }
	}

	if ($args{$LIMIT_OPTION} && $job_counter >= $args{$LIMIT_OPTION})
	{
	    last;
	}
    }

    if (not $args{$LOCAL_OPTION})
    {
	print STDOUT "\n$job_counter job(s) launched\n";
    }
    else
    {
	print STDOUT "\n$job_counter command(s) run\n";
    }
}

sub help
{
    my $HELP = <<HELP;
Syntax: $0 -$INPUT_OPTION <dir> -$CHUNKS_OPTION <dir> -$ABUNDANCES_OPTION <dir> [-$SIZE_OPTION <int>] [-$THREADS_OPTION <int>] [-$LOCAL_OPTION] [-$QUEUE_OPTION <queue>] [-$LIMIT_OPTION <jobs>] [-$FORCE_OPTION] [-$TEST_OPTION]

Launch gappa chunkify via qsub on a set of subdirectories of
'-$INPUT_OPTION', each containing FASTA files of reads mapped to a
gene. Will run one qsub job per gene subdirectory.

gappa chunkify deduplicates and then splits the sequences into
equal-sized FASTA files (as specified in '-$SIZE_OPTION').

The output directory of chunks can then be used as input to PaPaRa and
EPA. The abundances can be used with gappa unchunkify after running
PaPaRa and EPA.

gappa executable: $GAPPA_EXECUTABLE_PATH
File prefix for individual chunk files: $GAPPA_CHUNK_FILE_PREFIX
File prefix for abundance files: $GAPPA_ABUNDANCES_PREFIX
File extension for abundance files: $GAPPA_ABUNDANCES_EXTENSION

Skips subdirectories with existing output files in
'-$ABUNDANCES_OPTION' corresponding to those in '-$INPUT_OPTION' and
at least one chunk in '-$CHUNKS_OPTION'.  These files may be
uncompressed or gzipped (with $GZIP_FILE_EXTENSION extension).

    -$HELP_OPTION : print this message
    -$INPUT_OPTION : input directory, with one subdirectory per gene
    -$CHUNKS_OPTION : output directory for chunks (will create one subdirectory per input gene)
    -$ABUNDANCES_OPTION : output directory for abundances (will create one subdirectory per
                  input gene)
    -$SIZE_OPTION : number of sequences per chunk (default $GAPPA_CHUNKIFY_DEFAULT_CHUNK_SIZE)
    -$THREADS_OPTION : number of threads per gappa run (default $GAPPA_DEFAULT_THREADS)
    -$LOCAL_OPTION : instead of launching jobs via qsub, run jobs locally and sequentially
    -$QUEUE_OPTION : queue for qsub submission (default $QSUB_DEFAULT_QUEUE_NAME)
    -$LIMIT_OPTION : only launch this many jobs
    -$FORCE_OPTION : re-run even if previous gappa output exists (otherwise skip)
    -$TEST_OPTION : do not launch commands or write files, only print what would have run

HELP

    print STDERR $HELP;
}

&main();
