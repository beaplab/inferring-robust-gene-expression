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
use Constants qw ($DIRECTORY_DELIMITER $QSUB_DEFAULT_QUEUE_NAME $GAPPA_EXECUTABLE_PATH $GAPPA_DEFAULT_THREADS
                  $JPLACE_EXTENSION $GZIP_FILE_EXTENSION $GAPPA_MULTIPLICITY_WRAPPER_SCRIPT_PATH);

# names of command line options
my $HELP_OPTION = 'help';
my $JPLACES_OPTION = 'jplaces';
my $FASTA_OPTION = 'fasta';
my $OUTPUT_OPTION = 'output';
my $THREADS_OPTION = 'threads';
my $LOCAL_OPTION = 'local';
my $QUEUE_OPTION = 'queue';
my $LIMIT_OPTION = 'limit';
my $FORCE_OPTION = 'force';
my $TEST_OPTION = 'test';

# types for command line options; see 'Getopt::Long' Perl documentation for information on option types
my %OPTION_TYPES = ($HELP_OPTION => '',
		    $JPLACES_OPTION => '=s',
		    $FASTA_OPTION => '=s',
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
    
    if ($args{$HELP_OPTION} || (not ($args{$JPLACES_OPTION} && $args{$FASTA_OPTION} && $args{$OUTPUT_OPTION})))
    {
	&help();
	exit;
    }

    foreach my $option ($JPLACES_OPTION, $FASTA_OPTION, $OUTPUT_OPTION)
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

	my $fasta_directory = $args{$FASTA_OPTION} . $DIRECTORY_DELIMITER . $gene_name;
	my $output_directory = $args{$OUTPUT_OPTION} . $DIRECTORY_DELIMITER . $gene_name;
	
	if (-d $output_directory)
	{
	    if (not $args{$FORCE_OPTION})
	    {
		# check that each expected output file in the directory exists and is non-zero size; there
		# should be one output file for each file in the jplaces directory
		opendir(JPLACES_DIR, $jplaces_directory) || die "ERROR: could not open directory '$jplaces_directory' " .
		    "for read";
	
		my $missing_output_files = 0;
		
		foreach my $jplace_file (readdir(JPLACES_DIR))
		{
		    if ($jplace_file =~ /^(.*?)\Q$JPLACE_EXTENSION\E$/)
		    {
			my $output_file_path = $output_directory . $DIRECTORY_DELIMITER . $1 . $JPLACE_EXTENSION;

			if (((not -e $output_file_path) || -z $output_file_path) &&
			    ((not -e $output_file_path . $GZIP_FILE_EXTENSION) || -z $output_file_path . $GZIP_FILE_EXTENSION))
			{
			    $missing_output_files = 1;
			    
			    last;
			}
		    }
		}
		
		closedir JPLACES_DIR || die "ERROR: could not close directory '$jplaces_directory' after read";

		if (not $missing_output_files)
		{
		    print STDOUT "Output directory '$output_directory' and all expected output files exist and are " .
			"non-zero size, skipping\n";
		    
		    next;
		}
		else
		{
		    print STDOUT "Output directory '$output_directory' exists but some output files are missing or " .
			"are zero size, re-running\n";
		}
	    }
	    else
	    {
		print STDOUT "Output directory '$output_directory' exists, existing results will be overwritten\n";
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

	my @multiplicity_command = ($GAPPA_MULTIPLICITY_WRAPPER_SCRIPT_PATH,
				    "-$JPLACES_OPTION", &Cwd::abs_path($jplaces_directory),
				    "-$FASTA_OPTION", &Cwd::abs_path($fasta_directory),
				    "-$OUTPUT_OPTION", &Cwd::abs_path($output_directory),
				    "-$THREADS_OPTION", $threads_to_use,
				    # do not pass the limit option to the wrapper script, because it has a different
				    # meaning (it limits the number of files processed, not the number of directories)
				    $args{$FORCE_OPTION} ? "-$FORCE_OPTION" : "",
				    $args{$TEST_OPTION} ? "-$TEST_OPTION" : "");

	my $multiplicity_command = join(" ", @multiplicity_command);
	    
	if (not $args{$LOCAL_OPTION})
	{
	    my $job_name = "gm" . $gene_name;
	    
	    if (defined $jobs_on_cluster{$job_name})
	    {
		print STDOUT "Skipping, job '$job_name' already on queue\n";
		
		next;
	    }
	    
	    my $job_unique_id = join(".", ($script_unique_id, $job_counter));
	    
	    $job_counter++;
	    
	    print STDOUT "qsub $multiplicity_command\n";
	    
	    # launch with qsub
	    &Qsub::submit_job($job_unique_id, $multiplicity_command, $queue_to_use, $job_name,
			      0, $threads_to_use, 0, $args{$TEST_OPTION});
	}
	else
	{
	    print STDOUT "$multiplicity_command\n";

	    $job_counter++;

	    if (not $args{$TEST_OPTION})
	    {
		&IPC::Run::run(\@multiplicity_command) || die "ERROR: could not run '$multiplicity_command': $?";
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
Syntax: $0 -$JPLACES_OPTION <dir> -$FASTA_OPTION <dir> -$OUTPUT_OPTION <dir> [-$THREADS_OPTION <int>] [-$LOCAL_OPTION] [-$QUEUE_OPTION <queue>] [-$LIMIT_OPTION <jobs>] [-$FORCE_OPTION] [-$TEST_OPTION]

Launch gappa multiplicity wrapper script via qsub on a set of
subdirectories of '-$JPLACES_OPTION', each containing jplace files of
reads placed on a gene tree that were merged using gappa
unchunkify. Will run one qsub job per gene subdirectory, with
resulting output in one subdirectory of '-$OUTPUT_OPTION' per
gene. Multiplicities for reads are on the FASTA headers of the
original query files used as input to gappa chunkify, specified in the
'-$FASTA_OPTION' directory.

Input jplace files and FASTA files must be uncompressed. Output files
will be uncompressed (but if subsequently gzipped, will still be
compatible with other gappa commands).

gappa multiplicity adjusts the weights of reads as indicated in their
FASTA headers. For example, a uniquely mapped paired end read would be
given a weight of 0.5 (since it represents one of two sequences from
the same original DNA fragment), whereas a singleton read mapped to 3
different genes would have a weight of 0.33.

Wrapper script: $GAPPA_MULTIPLICITY_WRAPPER_SCRIPT_PATH
gappa executable: $GAPPA_EXECUTABLE_PATH

Skips subdirectories with existing output files corresponding to those
in '-$JPLACES_OPTION'. These files may be uncompressed or gzipped
(with $GZIP_FILE_EXTENSION extension).

    -$HELP_OPTION : print this message
    -$JPLACES_OPTION : input directory of jplace files (one subdirectory per gene, each
               containing one file per sample)
    -$FASTA_OPTION : input directory for original (pre-gappa chunkify) FASTA files (one
             subdirectory per input gene)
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
