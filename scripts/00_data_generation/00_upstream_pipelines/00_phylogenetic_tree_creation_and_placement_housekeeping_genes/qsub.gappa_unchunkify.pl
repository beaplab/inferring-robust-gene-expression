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
use Constants qw ($DIRECTORY_DELIMITER $QSUB_DEFAULT_QUEUE_NAME $GAPPA_EXECUTABLE_PATH $GAPPA_CHUNK_FILE_PREFIX
                  $GAPPA_CHUNK_NUMBER_EXPRESSION $EPANG_RESULT_FILE $GAPPA_DEFAULT_THREADS $GAPPA_ABUNDANCES_PREFIX
                  $GAPPA_ABUNDANCES_EXTENSION $JPLACE_EXTENSION $GZIP_FILE_EXTENSION);

# names of command line options
my $HELP_OPTION = 'help';
my $ABUNDANCES_OPTION = 'abundances';
my $JPLACES_OPTION = 'jplaces';
my $OUTPUT_OPTION = 'output';
my $THREADS_OPTION = 'threads';
my $LOCAL_OPTION = 'local';
my $QUEUE_OPTION = 'queue';
my $LIMIT_OPTION = 'limit';
my $FORCE_OPTION = 'force';
my $TEST_OPTION = 'test';

# types for command line options; see 'Getopt::Long' Perl documentation for information on option types
my %OPTION_TYPES = ($HELP_OPTION => '',
		    $ABUNDANCES_OPTION => '=s',
		    $JPLACES_OPTION => '=s',
		    $OUTPUT_OPTION => '=s',
		    $THREADS_OPTION => '=s',
		    $LOCAL_OPTION => '!',
		    $QUEUE_OPTION => '=s',
		    $LIMIT_OPTION => '=i',
		    $FORCE_OPTION => '!',
		    $TEST_OPTION => '!');

sub main 
{
    my %args = &GetOptions::get_options(\%OPTION_TYPES);

    if ($args{$HELP_OPTION} || (not ($args{$ABUNDANCES_OPTION} && $args{$JPLACES_OPTION} && $args{$OUTPUT_OPTION})))
    {
	&help();
	exit;
    }

    foreach my $option ($ABUNDANCES_OPTION, $JPLACES_OPTION, $OUTPUT_OPTION)
    {
	if (not -d $args{$option})
	{
	    die "ERROR: argument to '-$option', '$args{$option}' is not a directory";
	}
    }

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

    opendir(GENES_DIR, $args{$JPLACES_OPTION}) || die "ERROR: could not open directory '$args{$JPLACES_OPTION}' for read";

    my @gene_names = readdir(GENES_DIR);
    
    closedir GENES_DIR || die "ERROR: could not close directory '$args{$JPLACES_OPTION}' after read";

    # process subdirectories in sorted order (case insensitive), to make it easy to follow progress
    foreach my $gene_name (sort { lc($a) cmp lc($b) } @gene_names)
    {
	my $jplaces_directory = $args{$JPLACES_OPTION} . $DIRECTORY_DELIMITER . $gene_name;
	
	if ((not -d $jplaces_directory) || $gene_name eq "." || $gene_name eq "..")
	{
	    next;
	}

	print STDOUT "--- $gene_name ---\n";

	my $chunk_file_expression = &Cwd::abs_path($jplaces_directory) . $DIRECTORY_DELIMITER .
	    $GAPPA_CHUNK_FILE_PREFIX . $GAPPA_CHUNK_NUMBER_EXPRESSION . $DIRECTORY_DELIMITER . $EPANG_RESULT_FILE;

	my $first_chunk_result_file = $jplaces_directory . $DIRECTORY_DELIMITER . $GAPPA_CHUNK_FILE_PREFIX .
	    "0" . $DIRECTORY_DELIMITER . $EPANG_RESULT_FILE;

	if (-e $first_chunk_result_file . $GZIP_FILE_EXTENSION)
	{
	    $chunk_file_expression .= $GZIP_FILE_EXTENSION;
	}
	elsif (not -e $first_chunk_result_file)
	{
	    die "ERROR: results file for first chunk '$first_chunk_result_file' does not exist";
	}
	
	my $abundances_directory = $args{$ABUNDANCES_OPTION} . $DIRECTORY_DELIMITER . $gene_name;
	my $output_directory = $args{$OUTPUT_OPTION} . $DIRECTORY_DELIMITER . $gene_name;

	# make a list of input abundance file paths
	opendir(ABUNDANCES_DIR, $abundances_directory) || die "ERROR: could not open directory '$abundances_directory' " .
	    "for read";

	my @abundance_file_paths = ();
	
	# keep track of output paths to check for existing output, if the output directory exists and force is not
	# specified
	my @output_file_paths = ();

	my @abundance_files = readdir(ABUNDANCES_DIR);
	
	foreach my $abundance_file (sort @abundance_files)
	{
	    if ($abundance_file =~ /^\Q$GAPPA_ABUNDANCES_PREFIX\E(.*?)\Q$GAPPA_ABUNDANCES_EXTENSION\E$/ ||
		$abundance_file =~ /^\Q$GAPPA_ABUNDANCES_PREFIX\E(.*?)\Q$GAPPA_ABUNDANCES_EXTENSION$GZIP_FILE_EXTENSION\E$/)
	    {
		push(@abundance_file_paths, &Cwd::abs_path($abundances_directory) . $DIRECTORY_DELIMITER .
		     $abundance_file);
		
		push(@output_file_paths, $output_directory . $DIRECTORY_DELIMITER . $1 . $JPLACE_EXTENSION);
	    }
	}
	
	closedir ABUNDANCES_DIR || die "ERROR: could not close directory '$abundances_directory' after read";
	
	my @unchunkify_command = ($GAPPA_EXECUTABLE_PATH,
				  "prepare", "unchunkify",
				  "--threads", $threads_to_use,
				  "--abundances-path", @abundance_file_paths,
				  "--chunk-file-expression", $chunk_file_expression,
				  "--out-dir", &Cwd::abs_path($output_directory));

	if (-d $output_directory)
	{
	    if (not $args{$FORCE_OPTION})
	    {
		# check that each expected output file in the directory exists and is non-zero size; there
		# should be one output file for each file in the abundances directory
		my $missing_output_files = 0;
		
		foreach my $output_file_path (@output_file_paths)
		{
		    if (((not -e $output_file_path) || -z $output_file_path) &&
			((not -e $output_file_path . $GZIP_FILE_EXTENSION) || -z $output_file_path . $GZIP_FILE_EXTENSION))
		    {
			$missing_output_files = 1;
			
			last;
		    }
		}
		
		if (not $missing_output_files)
		{
		    print STDOUT "Output directory '$output_directory' and all expected output files exist and are " .
			"non-zero size, skipping\n";
		    
		    next;
		}
		else
		{
		    print STDOUT "Output directory '$output_directory' exists but some output files are missing or " .
			"are zero size, re-running and overwriting existing output\n";
		    
		    push(@unchunkify_command, "--allow-file-overwriting");
		}
	    }
	    else
	    {
		print STDOUT "Output directory '$output_directory' exists, existing results will be overwritten\n";
		
		push(@unchunkify_command, "--allow-file-overwriting");
	    }
	}
	else
	{
	    print STDOUT "mkdir $output_directory\n";
	    
	    if (not $args{$TEST_OPTION})
	    {
		mkdir $output_directory || die "ERROR: could not create directory '$output_directory'";
	    }
	}

	my $unchunkify_command = join(" ", @unchunkify_command);

	if (not $args{$LOCAL_OPTION})
	{
	    my $job_name = "gu" . $gene_name;
	    
	    if (defined $jobs_on_cluster{$job_name})
	    {
		print STDOUT "Skipping, job '$job_name' already on queue\n";
		
		next;
	    }
	    
	    my $job_unique_id = join(".", ($script_unique_id, $job_counter));
	    
	    $job_counter++;
	    
	    print STDOUT "qsub $unchunkify_command\n";
	    
	    # launch with qsub
	    &Qsub::submit_job($job_unique_id, $unchunkify_command, $queue_to_use, $job_name,
			      0, $threads_to_use, 0, $args{$TEST_OPTION});
	}
	else
	{
	    print STDOUT "$unchunkify_command\n";

	    $job_counter++;

	    if (not $args{$TEST_OPTION})
	    {
		&IPC::Run::run(\@unchunkify_command) || die "ERROR: could not run '$unchunkify_command': $?";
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
Syntax: $0 -$ABUNDANCES_OPTION <dir> -$JPLACES_OPTION <dir> -$OUTPUT_OPTION <dir> [-$THREADS_OPTION <int>] [-$LOCAL_OPTION] [-$QUEUE_OPTION <queue>] [-$LIMIT_OPTION <jobs>] [-$FORCE_OPTION] [-$TEST_OPTION]

Launch gappa unchunkify via qsub on a set of subdirectories of
'-$JPLACES_OPTION', each containing jplace files of reads placed on a
gene tree. If the jplace file for the first chunk
("$GAPPA_CHUNK_FILE_PREFIX\0") is uncompressed, then jplace files for
all chunks are expected to be uncompressed; if the first chunk jplace
file is gzipped (with $GZIP_FILE_EXTENSION extension), all are
expected to be gzipped. Original abundances of each hashed read are
expected to be in '-$ABUNDANCES_OPTION', and may be uncompressed or
gzipped. Will run one qsub job per gene subdirectory, with
resulting output in one subdirectory of '-$OUTPUT_OPTION' per gene.

gappa unchunkify merges jplace files that result from EPA-ng run on
input files that were previously split by gappa chunkify.

gappa executable: $GAPPA_EXECUTABLE_PATH
File prefix for individual chunk directories: $GAPPA_CHUNK_FILE_PREFIX
EPA-ng results file in each chunk directory: $EPANG_RESULT_FILE
File prefix for abundance files: $GAPPA_ABUNDANCES_PREFIX
File extension for abundance files: $GAPPA_ABUNDANCES_EXTENSION

Skips subdirectories with existing output files corresponding to those
in '-$ABUNDANCES_OPTION'. These files may be uncompressed or gzipped
(with $GZIP_FILE_EXTENSION extension).

    -$HELP_OPTION : print this message
    -$ABUNDANCES_OPTION : input directory for abundances (one subdirectory per
                  input gene)
    -$JPLACES_OPTION : input directory of jplace files (one subdirectory per gene, each
               containing one subdirectory per chunk)
    -$OUTPUT_OPTION : output directory (one subdirectory per input gene)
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
