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
                  $GAPPA_EXAMINE_EDPL_SUBCOMMAND $GAPPA_EXAMINE_LWR_SUBCOMMAND
                  %GAPPA_EXAMINE_SUBCOMMANDS @GAPPA_EXAMINE_LWR_EDPL_ARGUMENTS $JPLACE_EXTENSION
                  $GAPPA_EXAMINE_OUTPUT_HISTOGRAM_EXTENSION $GZIP_FILE_EXTENSION);

# names of command line options
my $HELP_OPTION = 'help';
my $SUBCOMMAND_OPTION = 'subcommand';
my $JPLACES_OPTION = 'jplaces';
my $OUTPUT_OPTION = 'output';
my $BINS_OPTION = 'bins';
my $MAX_OPTION = 'max';
my $THREADS_OPTION = 'threads';
my $LOCAL_OPTION = 'local';
my $QUEUE_OPTION = 'queue';
my $LIMIT_OPTION = 'limit';
my $FORCE_OPTION = 'force';
my $TEST_OPTION = 'test';

# types for command line options; see 'Getopt::Long' Perl documentation for information on option types
my %OPTION_TYPES = ($HELP_OPTION => '',
		    $SUBCOMMAND_OPTION => '=s',
		    $JPLACES_OPTION => '=s',
		    $OUTPUT_OPTION => '=s',
		    $BINS_OPTION => '=i',
		    $MAX_OPTION => '=f',
		    $THREADS_OPTION => '=s',
		    $LOCAL_OPTION => '!',
		    $QUEUE_OPTION => '=s',
		    $LIMIT_OPTION => '=i',
		    $FORCE_OPTION => '!',
		    $TEST_OPTION => '!');

sub main 
{
    my %args = &GetOptions::get_options(\%OPTION_TYPES);
    
    if ($args{$HELP_OPTION} || (not ($args{$SUBCOMMAND_OPTION} && $args{$JPLACES_OPTION} && $args{$OUTPUT_OPTION})))
    {
	&help();
	exit;
    }

    if (not defined $GAPPA_EXAMINE_SUBCOMMANDS{$args{$SUBCOMMAND_OPTION}})
    {
	die "'$args{$SUBCOMMAND_OPTION}' is not a supported subcommand in this launcher script";
    }
    
    if ($args{$MAX_OPTION} && $args{$SUBCOMMAND_OPTION} ne $GAPPA_EXAMINE_EDPL_SUBCOMMAND)
    {
	die "ERROR: option '-$MAX_OPTION' is only compatible with gappa examine $GAPPA_EXAMINE_EDPL_SUBCOMMAND subcommand";
    }

    foreach my $option ($JPLACES_OPTION, $OUTPUT_OPTION)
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

	my $gene_file_prefix = $gene_name . "." . $args{$SUBCOMMAND_OPTION} . ".";
	
	my $output_file_path = $args{$OUTPUT_OPTION} . $DIRECTORY_DELIMITER . $gene_file_prefix .
	    $GAPPA_EXAMINE_OUTPUT_HISTOGRAM_EXTENSION;

	opendir(SUBDIR, $jplaces_directory) || die "ERROR: could not open directory '$jplaces_directory' for read";

	my @jplace_input_paths = ();
	
	foreach my $jplace_file (readdir(SUBDIR))
	{
	    if ($jplace_file =~ /\Q$JPLACE_EXTENSION\E$/ || $jplace_file =~ /\Q$JPLACE_EXTENSION$GZIP_FILE_EXTENSION\E/)
	    {
		push(@jplace_input_paths, &Cwd::abs_path($jplaces_directory) . $DIRECTORY_DELIMITER . $jplace_file);
	    }
	}

	closedir SUBDIR || die "ERROR: could not close directory '$jplaces_directory' after read";
	
	my @examine_command = ($GAPPA_EXECUTABLE_PATH,
			       "examine", $args{$SUBCOMMAND_OPTION},
			       @GAPPA_EXAMINE_LWR_EDPL_ARGUMENTS,
			       "--file-prefix", $gene_file_prefix,
			       "--threads", $threads_to_use,
			       "--jplace-path", @jplace_input_paths,
			       "--out-dir", &Cwd::abs_path($args{$OUTPUT_OPTION}));

	if ($args{$BINS_OPTION})
	{
	    push(@examine_command, ("--histogram-bins", $args{$BINS_OPTION}));
	}

	if ($args{$MAX_OPTION})
	{
	    push(@examine_command, ("--histogram-max", $args{$MAX_OPTION}));
	}

	if (-e $output_file_path && (not -z $output_file_path))
	{
	    if ($args{$FORCE_OPTION})
	    {
		print STDOUT "Output file '$output_file_path' exists, existing file will be overwritten\n";

		push(@examine_command, "--allow-file-overwriting");
	    }
	    else
	    {
		print STDOUT "Output file '$output_file_path' exists, skipping\n";
		
		next;
	    }
	}
	
	my $examine_command = join(" ", @examine_command);
	    
	if (not $args{$LOCAL_OPTION})
	{
	    my $job_name = $args{$SUBCOMMAND_OPTION} . $gene_name;
	    
	    if (defined $jobs_on_cluster{$job_name})
	    {
		print STDOUT "Skipping, job '$job_name' already on queue\n";
		
		next;
	    }
	    
	    my $job_unique_id = join(".", ($script_unique_id, $job_counter));
	    
	    $job_counter++;
	    
	    print STDOUT "qsub $examine_command\n";
	    
	    # launch with qsub
	    &Qsub::submit_job($job_unique_id, $examine_command, $queue_to_use, $job_name,
			      0, $threads_to_use, 0, $args{$TEST_OPTION});
	}
	else
	{
	    print STDOUT "$examine_command\n";

	    $job_counter++;

	    if (not $args{$TEST_OPTION})
	    {
		&IPC::Run::run(\@examine_command) || die "ERROR: could not run '$examine_command': $?";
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
    my @GAPPA_EXAMINE_SUBCOMMANDS = sort keys %GAPPA_EXAMINE_SUBCOMMANDS;
    
    my $HELP = <<HELP;
Syntax: $0 -$SUBCOMMAND_OPTION <cmd> -$JPLACES_OPTION <dir> -$OUTPUT_OPTION <dir> [-$BINS_OPTION <int>] [-$MAX_OPTION <float>] [-$THREADS_OPTION <int>] [-$LOCAL_OPTION] [-$QUEUE_OPTION <queue>] [-$LIMIT_OPTION <jobs>] [-$FORCE_OPTION] [-$TEST_OPTION]

Launch gappa examine via qsub on a set of subdirectories of
'-$JPLACES_OPTION', each containing jplace files of reads placed on a
gene tree. Will run one qsub job per gene subdirectory, processing all
of the files in the subdirectory.

Available gappa examine subcommands: @GAPPA_EXAMINE_SUBCOMMANDS

gappa executable: $GAPPA_EXECUTABLE_PATH

    -$HELP_OPTION : print this message
    -$SUBCOMMAND_OPTION : gappa examine subcommand to run
    -$JPLACES_OPTION : input directory of jplace files (one subdirectory per gene, each
               containing one file per sample)
    -$OUTPUT_OPTION : output directory
    -$BINS_OPTION : number of histogram bins, for subcommands $GAPPA_EXAMINE_EDPL_SUBCOMMAND and $GAPPA_EXAMINE_LWR_SUBCOMMAND (if not specified,
            uses the default gappa value)
    -$MAX_OPTION : maxmimum value for histogram bins, for subcommand $GAPPA_EXAMINE_EDPL_SUBCOMMAND (useful for comparing
           among samples, to ensure each histogram contains the same bins)
    -$THREADS_OPTION : number of threads per gappa run (default $GAPPA_DEFAULT_THREADS)
    -$LOCAL_OPTION : instead of launching jobs via qsub, run jobs locally and sequentially
    -$QUEUE_OPTION : queue for qsub submission (default $QSUB_DEFAULT_QUEUE_NAME)
    -$LIMIT_OPTION : only launch this many jobs
    -$FORCE_OPTION : re-run even if previous output exists (otherwise skip)
    -$TEST_OPTION : do not launch commands or write files, only print what would have run

HELP

    print STDERR $HELP;
}

&main();
