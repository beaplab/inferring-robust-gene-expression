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
use Constants qw ($DIRECTORY_DELIMITER $QSUB_DEFAULT_QUEUE_NAME $COMPRESSED_FASTA_EXTENSION
                  $FORWARD_READ_SUFFIX $REVERSE_READ_SUFFIX $QSUB_EXECUTABLE_PATH
                  $LASTAL_WRAPPER_SCRIPT_PATH $LASTAL_EXECUTABLE_PATH @LASTAL_ARGUMENTS);

# names of command line options
my $HELP_OPTION = 'help';
my $INPUT_OPTION = 'input';
my $TARGET_OPTION = 'target';
my $OUTPUT_OPTION = 'output';
my $HEAD_OPTION = 'head';
my $EXTENSION_OPTION = 'extension';
my $QUEUE_OPTION = 'queue';
my $LIMIT_OPTION = 'limit';
my $FORCE_OPTION = 'force';
my $TEST_OPTION = 'test';

# types for command line options; see 'Getopt::Long' Perl documentation for information on option types
my %OPTION_TYPES = ($HELP_OPTION => '',
		    $INPUT_OPTION => '=s',
		    $TARGET_OPTION => '=s',
		    $OUTPUT_OPTION => '=s',
		    $HEAD_OPTION => '=i',
		    $EXTENSION_OPTION => '=s',
		    $QUEUE_OPTION => '=s',
		    $LIMIT_OPTION => '=i',
		    $FORCE_OPTION => '!',
		    $TEST_OPTION => '!');

sub main 
{
    my %args = &GetOptions::get_options(\%OPTION_TYPES);

    if ($args{$HELP_OPTION} || (not ($args{$INPUT_OPTION} && $args{$TARGET_OPTION} && $args{$OUTPUT_OPTION})))
    {
	&help();
	exit;
    }

    if (not -e $args{$TARGET_OPTION})
    {
	die "ERROR: target database '$args{$TARGET_OPTION}' does not exist";
    }

    # when lastdb creates a database, it names new files after removing the original extension; e.g., if the input file
    # for database creation is xxx.fasta, the output database files will be called xxx.bck, xxx.des, etc.
    # however, the input file to lastal must be specified without the original extension
    my @file_name_tokens = split(/\./, &Cwd::abs_path($args{$TARGET_OPTION}));

    pop @file_name_tokens;

    my $target_path_without_extension = join(".", @file_name_tokens);

    my $extension_to_use = $args{$EXTENSION_OPTION} || $COMPRESSED_FASTA_EXTENSION;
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
	if ($file !~ /(.*?)\Q$extension_to_use\E$/o)
	{
	    next;
	}
	
	my $sample_name = $1;

	print STDOUT "--- $sample_name ---\n";

	my $input_fasta_file = $args{$INPUT_OPTION} . $DIRECTORY_DELIMITER . $file;
	   
	my @lastal_wrapper_command = ($LASTAL_WRAPPER_SCRIPT_PATH,
				      "-$INPUT_OPTION", &Cwd::abs_path($input_fasta_file),
				      "-$TARGET_OPTION", $target_path_without_extension,
				      "-$OUTPUT_OPTION", &Cwd::abs_path($args{$OUTPUT_OPTION}),
				      "-$HEAD_OPTION", $args{$HEAD_OPTION} || 0,
				      $args{$FORCE_OPTION} ? "-$FORCE_OPTION" : "",
				      $args{$TEST_OPTION} ? "-$TEST_OPTION" : "");
	
	my $lastal_wrapper_command = join(" ", @lastal_wrapper_command);

	my $job_name = "la" . $sample_name;
	
	if (defined $jobs_on_cluster{$job_name})
	{
	    print STDOUT "Skipping, job '$job_name' already on queue\n";
	    
	    next;
	}
	
	my $job_unique_id = $script_unique_id . "." . $job_counter;
	
	$job_counter++;
	
	print STDOUT "qsub $lastal_wrapper_command\n";
	
	# launch with qsub
	&Qsub::submit_job($job_unique_id, $lastal_wrapper_command, $queue_to_use, $job_name, 0,
			  1, 0, $args{$TEST_OPTION});
	
	if ($args{$LIMIT_OPTION} && $job_counter >= $args{$LIMIT_OPTION})
	{
	    last;
	}
    }
    
    print STDOUT "$job_counter job(s) launched\n";
}

sub help
{
    my $HELP = <<HELP;
Syntax: $0 -$INPUT_OPTION <dir> -$TARGET_OPTION <lastdb> -$OUTPUT_OPTION <dir> [-$HEAD_OPTION <int>] [-$EXTENSION_OPTION <ext>] [-$QUEUE_OPTION <queue>] [-$LIMIT_OPTION <int>] [-$FORCE_OPTION] [-$TEST_OPTION]

Launch LAST on a set of paired end read files in the directory
'-$INPUT_OPTION' via qsub.

Launches one wrapper Perl script per gzip-compressed paired
interleaved FASTA file. The target database should be prepared with
create_LAST_database.pl.

Output mapped reads, the genes to which they map, and their
weight. One directory will be created per input file, with one output
file per gene. Each read in a paired end is half weight (because they
both come from the same original DNA/RNA fragment). Multiple mappings
with the same score share weight among them.

If both reads in a pair are mapped, only accept pairs that map to the
same gene in opposite orientations.
    
Wrapper Perl script to read FASTQ files and launch lastal: $LASTAL_WRAPPER_SCRIPT_PATH
lastal executable: $LASTAL_EXECUTABLE_PATH
lastal arguments: @LASTAL_ARGUMENTS

(The value for the minimum alignment score, -e, is taken from
PhyloSift https://github.com/gjospin/PhyloSift)

Note: because the default write mode for output files is to append,
the default behavior when running on the same input file more than
once will be to duplicate results (unless '-$FORCE_OPTION' is
specified, in which case output files are overwritten).
    
    -$HELP_OPTION : print this message
    -$INPUT_OPTION : input directory with paired interleaved gzip-compressed FASTA files
    -$TARGET_OPTION : lastdb-formatted database mapping target
    -$OUTPUT_OPTION : output directory for read mappings (in FASTA format); one subdirectory
              per gene, each with one output FASTA file named by the input file
    -$HEAD_OPTION : stop after this number of passing mapped reads (per input file)
    -$EXTENSION_OPTION : extension for input FASTQ files (default $COMPRESSED_FASTA_EXTENSION)
    -$QUEUE_OPTION : queue for qsub submission (default $QSUB_DEFAULT_QUEUE_NAME)
    -$LIMIT_OPTION : only launch this many jobs
    -$FORCE_OPTION : overwrite previous LAST output files (otherwise append)
    -$TEST_OPTION : do not launch commands or write files, only print what would have run
   
HELP

    print STDERR $HELP;
}

&main();
