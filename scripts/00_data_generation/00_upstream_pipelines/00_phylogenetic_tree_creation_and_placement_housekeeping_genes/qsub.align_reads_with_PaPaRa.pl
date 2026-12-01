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
use Constants qw ($DIRECTORY_DELIMITER $QSUB_DEFAULT_QUEUE_NAME $PAPARA_EXECUTABLE_PATH $PAPARA_WRAPPER_SCRIPT_PATH
                  @PAPARA_ARGUMENTS $OUTPUT_PHYLIP_EXTENSION $RAXMLNG_OUTPUT_TREE_EXTENSION $DEFAULT_INPUT_FASTA_EXTENSION
                  $GZIP_FILE_EXTENSION $PAPARA_DEFAULT_THREADS);

# names of command line options
my $HELP_OPTION = 'help';
my $READS_OPTION = 'reads';
my $ALIGNMENT_OPTION = 'alignment';
my $TREE_OPTION = 'tree';
my $OUTPUT_OPTION = 'output';
my $RETAIN_OPTION = 'retain';
my $EXTENSION_OPTION = 'extension';
my $THREADS_OPTION = 'threads';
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
		    $RETAIN_OPTION => '!',
		    $EXTENSION_OPTION => '=s',
		    $THREADS_OPTION => '=i',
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
    my $queue_to_use = $args{$QUEUE_OPTION} || $QSUB_DEFAULT_QUEUE_NAME;

    my %jobs_on_cluster = &Qsub::get_jobs_on_cluster($args{$TEST_OPTION} || 0);

    my $script_unique_id = &Qsub::generate_unique_id();
    my $job_counter = 0;

    opendir(GENES_DIR, $args{$READS_OPTION}) || die "ERROR: could not open directory '$args{$READS_OPTION}' for read";

    my @gene_names = readdir(GENES_DIR);
    
    closedir GENES_DIR || die "ERROR: could not close directory '$args{$READS_OPTION}' after read";

    # process subdirectories in sorted order (case insensitive), to make it easy to follow progress
    foreach my $gene_name (sort { lc($a) cmp lc($b) } @gene_names)
    {
	my $reads_directory = $args{$READS_OPTION} . $DIRECTORY_DELIMITER . $gene_name;
	
	if ((not -d $reads_directory) || $gene_name eq "." || $gene_name eq "..")
	{
	    next;
	}
	
	print STDOUT "--- $gene_name ---\n";

	my $alignment_file = $args{$ALIGNMENT_OPTION} . $DIRECTORY_DELIMITER . $gene_name . $OUTPUT_PHYLIP_EXTENSION;
	my $tree_file = $args{$TREE_OPTION} . $DIRECTORY_DELIMITER . $gene_name . $extension_to_use .
	    $RAXMLNG_OUTPUT_TREE_EXTENSION;

	foreach my $file ($alignment_file, $tree_file)
	{
	    if ((not -e $file) && (not -z $file))
	    {
		die "ERROR: '$file' does not exist or is zero size";
	    }
	}

	my $output_directory = $args{$OUTPUT_OPTION} . $DIRECTORY_DELIMITER . $gene_name;

	if (not -d $output_directory)
	{
	    print STDOUT "mkdir $output_directory\n";
	    
	    if (not $args{$TEST_OPTION})
	    {
		mkdir $output_directory || die "ERROR: could not create directory '$output_directory'";
	    }
	}

	opendir(READS_DIR, $reads_directory) || die "ERROR: could not open directory '$reads_directory' for read";

	my @reads_filenames = readdir(READS_DIR);

	closedir(READS_DIR) || die "ERROR: could not close directory '$reads_directory' after read";

	foreach my $reads_filename (sort @reads_filenames)
	{
	    if ($reads_filename eq "." || $reads_filename eq "..")
	    {
		next;
	    }
	    
	    my $input_reads_file = $reads_directory . $DIRECTORY_DELIMITER . $reads_filename;
	    my $output_aligned_reads_file = &Cwd::abs_path($output_directory) . $DIRECTORY_DELIMITER . $reads_filename;

	    my @filename_tokens = split(/\./, $reads_filename);

	    my $extension = pop @filename_tokens;

	    # if the input reads file is gzipped, then pop again in order to remove the uncompressed extension
	    # prior to joining the list to create the input reads file basename
	    if ("." . $extension eq $GZIP_FILE_EXTENSION)
	    {
		pop @filename_tokens;
	    }
	    # if the input reads file is not gzipped, add the gzip extension to the output file (which will
	    # be gzipped)
	    else
	    {
		$output_aligned_reads_file .= $GZIP_FILE_EXTENSION;
	    }
		
	    my $reads_file_basename = join(".", @filename_tokens);

	    if (-e $output_aligned_reads_file && (not -z $output_aligned_reads_file))
	    {
		if ($args{$FORCE_OPTION})
		{
		    print STDOUT "Output file '$output_aligned_reads_file' exists, existing file will be overwritten\n";
		}
		else
		{
		    print STDOUT "Output file '$output_aligned_reads_file' exists, skipping\n";

		    next;
		}
	    }

	    my @papara_command = ($PAPARA_WRAPPER_SCRIPT_PATH,
				  "-$READS_OPTION", &Cwd::abs_path($input_reads_file),
				  "-$ALIGNMENT_OPTION", &Cwd::abs_path($alignment_file),
				  "-$TREE_OPTION", &Cwd::abs_path($tree_file),
				  "-$OUTPUT_OPTION", $output_aligned_reads_file,
				  $args{$RETAIN_OPTION} ? "-$RETAIN_OPTION" : "",
				  "-$THREADS_OPTION", $args{$THREADS_OPTION} || $PAPARA_DEFAULT_THREADS,
				  $args{$FORCE_OPTION} ? "-$FORCE_OPTION" : "",
				  $args{$TEST_OPTION} ? "-$TEST_OPTION" : "");

	    my $papara_command = join(" ", @papara_command);

	    my $reads_file_identifier = $reads_file_basename;

	    if ($reads_file_basename =~ /(\d+)$/)
	    {
		$reads_file_identifier = $1;
	    }
	    
	    my $job_name = "ppr" . $gene_name . $reads_file_identifier;
	    
	    if (defined $jobs_on_cluster{$job_name})
	    {
		print STDOUT "Skipping, job '$job_name' already on queue\n";

		next;
	    }

	    my $job_unique_id = join(".", ($script_unique_id, $job_counter));

	    $job_counter++;

	    print STDOUT "qsub $papara_command\n";
	    
	    # launch with qsub
	    &Qsub::submit_job($job_unique_id, $papara_command, $queue_to_use, $job_name, 0, 1, 0, $args{$TEST_OPTION});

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

    print STDOUT "\n$job_counter job(s) launched\n";
}

sub help
{
    my $HELP = <<HELP;
Syntax: $0 -$READS_OPTION <dir> -$ALIGNMENT_OPTION <dir> -$TREE_OPTION <dir> -$OUTPUT_OPTION <dir> [-$RETAIN_OPTION] [-$EXTENSION_OPTION <ext>] [-$THREADS_OPTION <int>] [-$QUEUE_OPTION <queue>] [-$LIMIT_OPTION <jobs>] [-$FORCE_OPTION] [-$TEST_OPTION]

Run PaPaRa Perl wrapper script via qsub on files of query reads
contained in subdirectories of '-$READS_OPTION'. Query reads are in
FASTA format and may be uncompressed or gzipped (with
$GZIP_FILE_EXTENSION extension). For each subdirectory, creates a
corresponding subdirectory in '-$OUTPUT_OPTION' (if it does not exist)
to store PaPaRa output. The wrapper script splits the output PaPaRa
alignment to separate query sequences and also deletes intermediate
files (unless '-$RETAIN_OPTION' is specified). Output aligned reads
are gzipped.

For each subdirectory, expects to find a corresponding alignment in
PHYLIP format in the '-$ALIGNMENT_OPTION' directory, and corresponding
RAxML-NG tree in the '-$TREE_OPTION' directory. The base extension for
the tree file is specified in '-$EXTENSION_OPTION' (for RAxML-NG files
there are additional extensions). For example:

'-$READS_OPTION' contains subdirectories: a/ b/

'-$ALIGNMENT_OPTION': a$OUTPUT_PHYLIP_EXTENSION b$OUTPUT_PHYLIP_EXTENSION
'-$TREE_OPTION': a[-$EXTENSION_OPTION]$RAXMLNG_OUTPUT_TREE_EXTENSION b[-$EXTENSION_OPTION]$RAXMLNG_OUTPUT_TREE_EXTENSION

Wrapper script path: $PAPARA_WRAPPER_SCRIPT_PATH
PaPaRa executable: $PAPARA_EXECUTABLE_PATH
PaPaRa arguments: @PAPARA_ARGUMENTS

    -$HELP_OPTION : print this message
    -$READS_OPTION : directory containing subdirectories with reads in FASTA format for
             alignment
    -$ALIGNMENT_OPTION : directory containing alignments, with names matching reads
                  subdirectories, in PHYLIP format
    -$TREE_OPTION : directory containing trees, with names matching reads subdirectories
    -$OUTPUT_OPTION : output directory for gzipped, PaPaRa-aligned query reads
    -$RETAIN_OPTION : do not delete intermediate PaPaRa output files
    -$EXTENSION_OPTION : base extension for trees (default $DEFAULT_INPUT_FASTA_EXTENSION)
    -$THREADS_OPTION : number of threads per PaPaRa run (default $PAPARA_DEFAULT_THREADS)
    -$QUEUE_OPTION : queue for qsub submission (default $QSUB_DEFAULT_QUEUE_NAME)
    -$LIMIT_OPTION : only launch this many jobs
    -$FORCE_OPTION : re-run even if previous PaPaRa output exists (otherwise skip)
    -$TEST_OPTION : do not launch commands or write files, only print what would have run

HELP

    print STDERR $HELP;
}

&main();
