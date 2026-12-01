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
use Constants qw ($DIRECTORY_DELIMITER $QSUB_DEFAULT_QUEUE_NAME $EPANG_EXECUTABLE_PATH $EPANG_DEFAULT_THREADS
                  $RAXMLNG_OUTPUT_MODEL_EXTENSION $RAXMLNG_OUTPUT_TREE_EXTENSION $DEFAULT_INPUT_FASTA_EXTENSION
                  $GZIP_FILE_EXTENSION $EPANG_LOG_FILE $TAIL_EXECUTABLE_PATH $TAIL_LAST_LINE_ARGUMENT
                  $EPANG_SUCCESSFUL_FINISH_REGEXP);

# names of command line options
my $HELP_OPTION = 'help';
my $READS_OPTION = 'reads';
my $ALIGNMENT_OPTION = 'alignment';
my $TREE_OPTION = 'tree';
my $OUTPUT_OPTION = 'output';
my $EXTENSION_OPTION = 'extension';
my $THREADS_OPTION = 'threads';
my $LOCAL_OPTION = 'local';
my $QUEUE_OPTION = 'queue';
my $LIMIT_OPTION = 'limit';
my $FORCE_OPTION = 'force';
my $TEST_OPTION = 'test';

# types for command line options; see 'Getopt::Long' Perl documentation for information on option types
my %OPTION_TYPES = ($HELP_OPTION => '',
		    $READS_OPTION => '=s',
		    $ALIGNMENT_OPTION => '=s',
		    $TREE_OPTION => '=s',
		    $OUTPUT_OPTION => '=s',
		    $EXTENSION_OPTION => '=s',
		    $THREADS_OPTION => '=s',
		    $LOCAL_OPTION => '!',
		    $QUEUE_OPTION => '=s',
		    $LIMIT_OPTION => '=i',
		    $FORCE_OPTION => '!',
		    $TEST_OPTION => '!');

sub main 
{
    my %args = &GetOptions::get_options(\%OPTION_TYPES);

    if ($args{$HELP_OPTION} || (not ($args{$READS_OPTION} && $args{$ALIGNMENT_OPTION} && $args{$TREE_OPTION} &&
				     $args{$OUTPUT_OPTION})))
    {
	&help();
	exit;
    }
    
    foreach my $option ($READS_OPTION, $ALIGNMENT_OPTION, $TREE_OPTION, $OUTPUT_OPTION)
    {
	if (not -d $args{$option})
	{
	    die "ERROR: argument to '-$option', '$args{$option}' is not a directory";
	}
    }

    my $extension_to_use = $args{$EXTENSION_OPTION} || $DEFAULT_INPUT_FASTA_EXTENSION;
    my $threads_to_use = $args{$THREADS_OPTION} || $EPANG_DEFAULT_THREADS;
    my $queue_to_use = $args{$QUEUE_OPTION} || $QSUB_DEFAULT_QUEUE_NAME;

    my %jobs_on_cluster;
    my $script_unique_id;

    if (not $args{$LOCAL_OPTION})
    {
	%jobs_on_cluster = &Qsub::get_jobs_on_cluster($args{$TEST_OPTION} || 0);
	$script_unique_id = &Qsub::generate_unique_id();
    }

    my $job_counter = 0;

    opendir(READS_DIR, $args{$READS_OPTION}) || die "ERROR: could not open directory '$args{$READS_OPTION}' for read";

    my @gene_names = readdir(READS_DIR);
    
    closedir READS_DIR || die "ERROR: could not close directory '$args{$READS_OPTION}' after read";

    # process subdirectories in sorted order (case insensitive), to make it easy to follow progress
    foreach my $gene_name (sort { lc($a) cmp lc($b) } @gene_names)
    {
	my $reads_directory = $args{$READS_OPTION} . $DIRECTORY_DELIMITER . $gene_name;
	
	if ((not -d $reads_directory) || $gene_name eq "." || $gene_name eq "..")
	{
	    next;
	}
	
	print STDOUT "--- $gene_name ---\n";

	my $alignment_file = $args{$ALIGNMENT_OPTION} . $DIRECTORY_DELIMITER . $gene_name . $extension_to_use;
	my $tree_file = $args{$TREE_OPTION} . $DIRECTORY_DELIMITER . $gene_name . $extension_to_use .
	    $RAXMLNG_OUTPUT_TREE_EXTENSION;
	my $model_file = $args{$TREE_OPTION} . $DIRECTORY_DELIMITER . $gene_name . $extension_to_use .
	    $RAXMLNG_OUTPUT_MODEL_EXTENSION;

	foreach my $file ($alignment_file, $tree_file, $model_file)
	{
	    if ((not -e $file) && (not -z $file))
	    {
		die "ERROR: '$file' does not exist or is zero size";
	    }
	}

	my $output_base_directory = &Cwd::abs_path($args{$OUTPUT_OPTION}) . $DIRECTORY_DELIMITER . $gene_name;

	if (not -d $output_base_directory)
	{
	    print STDOUT "mkdir $output_base_directory\n";
	    
	    if (not $args{$TEST_OPTION})
	    {
		mkdir $output_base_directory || die "ERROR: could not create directory '$output_base_directory'";
	    }
	}

	opendir(READS_FILES, $reads_directory) || die "ERROR: could not open directory '$reads_directory' for read";

	my @reads_files = readdir(READS_FILES);

	closedir(READS_FILES) || die "ERROR: could not close directory '$reads_directory' after read";

	foreach my $reads_filename (sort @reads_files)
	{
	    if ($reads_filename eq "." || $reads_filename eq "..")
	    {
		next;
	    }
	    
	    my $reads_file = $reads_directory . $DIRECTORY_DELIMITER . $reads_filename;

	    my @filename_tokens = split(/\./, $reads_filename);

	    my $reads_file_extension = pop @filename_tokens;

	    # if the input reads file is gzipped, remove the gzip extension as well as the subsequent one (for example,
	    # remove .fasta.gz) to derive the file basename
	    if ("." . $reads_file_extension eq $GZIP_FILE_EXTENSION)
	    {
		pop @filename_tokens;
	    }
	    
	    my $reads_file_basename = join(".", @filename_tokens);

	    my $epa_output_directory = $output_base_directory . $DIRECTORY_DELIMITER . $reads_file_basename;

	    my @epang_command = ($EPANG_EXECUTABLE_PATH,
				 "--threads", $threads_to_use,
				 "--ref-msa", &Cwd::abs_path($alignment_file),
				 "--tree", &Cwd::abs_path($tree_file),
				 "--model", &Cwd::abs_path($model_file),
				 "--query", &Cwd::abs_path($reads_file),
				 "--outdir", $epa_output_directory);

	    if (not -d $epa_output_directory)
	    {
		print STDOUT "mkdir $epa_output_directory\n";

		if (not $args{$TEST_OPTION})
		{
		    mkdir $epa_output_directory || die "ERROR: could not create directory '$epa_output_directory'";
		}
	    }

	    my $epa_log_file = $epa_output_directory . $DIRECTORY_DELIMITER . $EPANG_LOG_FILE;

	    if (-e $epa_log_file)
	    {
		my $tail_command = join(" ", ($TAIL_EXECUTABLE_PATH, $TAIL_LAST_LINE_ARGUMENT, $epa_log_file));
		
		# read the last line of the log file and ensure it matches a successfully finished run
		open(LOG, "$tail_command |") || die "ERROR: could not open input pipe '$tail_command' for read";

		my $last_log_line = <LOG>;

		my $successful_finish = 0;

		if ($last_log_line =~ /$EPANG_SUCCESSFUL_FINISH_REGEXP/o)
		{
		    $successful_finish = 1;
		}

		# modify standard filehandle close error checking because of piped input
		if (not close LOG)
		{
		    # from Perl documentation on close: "If the only problem was that the program exited non-zero,
		    # $! will be set to 0"
		    if ($!)
		    {
			die "ERROR: could not close input pipe '$tail_command' after read: $!";
		    }
		}
		
		# if the last line of the log file does not indicate a successful finish from the previous run,
		# rerun, and use the redo option 
		if (not $successful_finish)
		{
		    push(@epang_command, "--redo");
		}
		else
		{
		    # or use the redo option if force is specified
		    if ($args{$FORCE_OPTION})
		    {
			print STDOUT "Log file '$epa_log_file' exists, existing results will be overwritten\n";

			push(@epang_command, "--redo");
		    }
		    else
		    {
			print STDOUT "Log file '$epa_log_file' exists and indicates a successful run, skipping\n";
			
			next;
		    }
		}
	    }
	
	    my $epang_command = join(" ", @epang_command);
	    
	    if (not $args{$LOCAL_OPTION})
	    {
		my $job_name = "epa" . $gene_name . substr($reads_file_basename, -4);
		
		if (defined $jobs_on_cluster{$job_name})
		{
		    print STDOUT "Skipping, job '$job_name' already on queue\n";
		    
		    next;
		}
		
		my $job_unique_id = join(".", ($script_unique_id, $job_counter));
		
		$job_counter++;
		
		print STDOUT "qsub $epang_command\n";
		
		# launch with qsub
		&Qsub::submit_job($job_unique_id, $epang_command, $queue_to_use, $job_name, 0,
				  $threads_to_use, 0, $args{$TEST_OPTION});
	    }
	    else
	    {
		print STDOUT "$epang_command\n";
		
		$job_counter++;
		
		if (not $args{$TEST_OPTION})
		{
		    &IPC::Run::run(\@epang_command) || die "ERROR: could not run '$epang_command': $?";
		}
	    }

	    if ($args{$LIMIT_OPTION} && $job_counter >= $args{$LIMIT_OPTION})
	    {
		last;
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
Syntax: $0 -$READS_OPTION <dir> -$ALIGNMENT_OPTION <dir> -$TREE_OPTION <dir> -$OUTPUT_OPTION <dir> [-$EXTENSION_OPTION <ext>] [-$THREADS_OPTION <int>] [-$LOCAL_OPTION] [-$QUEUE_OPTION <queue>] [-$LIMIT_OPTION <jobs>] [-$FORCE_OPTION] [-$TEST_OPTION]

Run EPA-ng via qsub on files of aligned query reads contained in
subdirectories of '-$READS_OPTION'. For each subdirectory, creates a
corresponding subdirectory in '-$OUTPUT_OPTION' (if it does not
exist), and within that subdirectory, creates one directory per query
read file to store EPA-ng output.

For each subdirectory, expects to find a corresponding alignment in
the '-$ALIGNMENT_OPTION' directory, and corresponding RAxML-NG tree
and model files in the '-$TREE_OPTION' directory. The extension for
these files is specified in '-$EXTENSION_OPTION' (for RAxML-NG files
there are additional extensions). For example:

'-$READS_OPTION' contains subdirectories: a/ b/

'-$ALIGNMENT_OPTION': a[-$EXTENSION_OPTION] b[-$EXTENSION_OPTION] 
'-$TREE_OPTION': a[-$EXTENSION_OPTION]$RAXMLNG_OUTPUT_TREE_EXTENSION b[-$EXTENSION_OPTION]$RAXMLNG_OUTPUT_TREE_EXTENSION
     and: a[-$EXTENSION_OPTION]$RAXMLNG_OUTPUT_MODEL_EXTENSION b[-$EXTENSION_OPTION]$RAXMLNG_OUTPUT_MODEL_EXTENSION 

EPA-ng executable: $EPANG_EXECUTABLE_PATH

    -$HELP_OPTION : print this message
    -$READS_OPTION : directory containing subdirectories with aligned reads for placement
    -$ALIGNMENT_OPTION : directory containing alignments, with names matching reads
                  subdirectories
    -$TREE_OPTION : directory containing trees and models, with names matching reads
             subdirectories
    -$OUTPUT_OPTION : output directory for EPA-ng output
    -$EXTENSION_OPTION : extension for alignments/trees/models (default $DEFAULT_INPUT_FASTA_EXTENSION)
    -$THREADS_OPTION : number of threads per EPA-ng run (default $EPANG_DEFAULT_THREADS)
    -$LOCAL_OPTION : instead of launching jobs via qsub, run jobs locally and sequentially
    -$QUEUE_OPTION : queue for qsub submission (default $QSUB_DEFAULT_QUEUE_NAME)
    -$LIMIT_OPTION : only launch this many jobs
    -$FORCE_OPTION : re-run even if previous EPA-ng output exists (otherwise skip)
    -$TEST_OPTION : do not launch commands or write files, only print what would have run

HELP

    print STDERR $HELP;
}

&main();
