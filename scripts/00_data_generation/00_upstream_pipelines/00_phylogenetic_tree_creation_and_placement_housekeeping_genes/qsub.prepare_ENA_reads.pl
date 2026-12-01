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
use Table;
use Constants qw ($DIRECTORY_DELIMITER $QSUB_DEFAULT_QUEUE_NAME $COMPRESSED_FASTQ_EXTENSION $COMPRESSED_FASTA_EXTENSION
                  $FORWARD_READ_SUFFIX $REVERSE_READ_SUFFIX $QSUB_EXECUTABLE_PATH
                  $PREPARE_ENA_READS_SCRIPT_PATH
                  @TARA_SIZE_FRACTIONS_TO_INCLUDE @TARA_DEPTHS_TO_INCLUDE @TARA_INSTRUMENT_MODELS_TO_INCLUDE
                  @TARA_LIBRARY_LAYOUTS_TO_INCLUDE $TARA_SAMPLE_NAME_DELIMITER $FORWARD_READ_SUFFIX
                  $REVERSE_READ_SUFFIX $ENA_RUN_ID_COLUMN $ENA_TARA_STATION_COLUMN
                  $ENA_TARA_SIZE_FRACTION_COLUMN $ENA_TARA_DEPTH_COLUMN
                  $ENA_TARA_INSTRUMENT_MODEL_COLUMN $ENA_TARA_LIBRARY_LAYOUT_COLUMN
                  $PRINSEQ_LOW_COMPLEXITY_CUTOFF $PRINSEQ_WINDOWSIZE $PRINSEQ_WINDOWSTEP
                  @PRINSEQ_WINDOWSIZEARRAY $PRINSEQ_POINTFIVE $PRINSEQ_ONEOVERLOG62);

# names of command line options
my $HELP_OPTION = 'help';
my $INPUT_OPTION = 'input';
my $OUTPUT_OPTION = 'output';
my $INFO_OPTION = 'info';
my $COUNTS_OPTION = 'counts';
my $SPLIT_OPTION = 'split';
my $HEAD_OPTION = 'head';
my $EXTENSION_OPTION = 'extension';
my $QUEUE_OPTION = 'queue';
my $LIMIT_OPTION = 'limit';
my $FORCE_OPTION = 'force';
my $TEST_OPTION = 'test';

# types for command line options; see 'Getopt::Long' Perl documentation for information on option types
my %OPTION_TYPES = ($HELP_OPTION => '',
		    $INPUT_OPTION => '=s',
		    $OUTPUT_OPTION => '=s',
		    $INFO_OPTION => '=s',
		    $COUNTS_OPTION => '=s',
		    $SPLIT_OPTION => '=i',
		    $HEAD_OPTION => '=i',
		    $EXTENSION_OPTION => '=s',
		    $QUEUE_OPTION => '=s',
		    $LIMIT_OPTION => '=i',
		    $FORCE_OPTION => '!',
		    $TEST_OPTION => '!');

sub main 
{
    my %args = &GetOptions::get_options(\%OPTION_TYPES);

    if ($args{$HELP_OPTION} || (not ($args{$INPUT_OPTION} && $args{$OUTPUT_OPTION} && $args{$INFO_OPTION} &&
				     $args{$COUNTS_OPTION})))
    {
	&help();
	exit;
    }

    my $extension_to_use = $args{$EXTENSION_OPTION} || $COMPRESSED_FASTQ_EXTENSION;
    my $queue_to_use = $args{$QUEUE_OPTION} || $QSUB_DEFAULT_QUEUE_NAME;

    # build hashes for easy lookup of size fractions, depths, etc., to be included
    my %SIZE_FRACTIONS_TO_INCLUDE = ();

    foreach my $size_fraction (@TARA_SIZE_FRACTIONS_TO_INCLUDE)
    {
	$SIZE_FRACTIONS_TO_INCLUDE{$size_fraction} = 1;
    }

    my %DEPTHS_TO_INCLUDE = ();

    foreach my $depth (@TARA_DEPTHS_TO_INCLUDE)
    {
	$DEPTHS_TO_INCLUDE{$depth} = 1;
    }

    my %INSTRUMENT_MODELS_TO_INCLUDE = ();

    foreach my $instrument_model (@TARA_INSTRUMENT_MODELS_TO_INCLUDE)
    {
	$INSTRUMENT_MODELS_TO_INCLUDE{$instrument_model} = 1;
    }

    my %LIBRARY_LAYOUTS_TO_INCLUDE = ();

    foreach my $library_layout (@TARA_LIBRARY_LAYOUTS_TO_INCLUDE)
    {
	$LIBRARY_LAYOUTS_TO_INCLUDE{$library_layout} = 1;
    }
    
    # read input directory to build list of gzipped FASTQ files to process
    my %forward_input_files = ();
    my %reverse_input_files = ();

    opendir(INPUT_DIR, $args{$INPUT_OPTION}) || die "ERROR: could not open directory '$args{$INPUT_OPTION}' for read";

    foreach my $file (readdir(INPUT_DIR))
    {
	if ($file =~ /(.*?)\Q$extension_to_use\E$/o)
	{
	    my $run_id_and_direction = $1;

	    my $read_file = $args{$INPUT_OPTION} . $DIRECTORY_DELIMITER . $file;
	    
	    if ($run_id_and_direction =~ /(.*?)$FORWARD_READ_SUFFIX/)
	    {
		# record input file names by ENA run identifier
		$forward_input_files{$1} = $read_file;
	    }
	    elsif ($run_id_and_direction =~ /(.*?)$REVERSE_READ_SUFFIX/)
	    {
		$reverse_input_files{$1} = $read_file;
	    }
	    else
	    {
		die "ERROR: could not determine sequencing direction for read file '$read_file'";
	    }
	}
    }

    closedir INPUT_DIR || die "ERROR: could not close directory '$args{$INPUT_OPTION}' after read";

    # ensure that all read files are paired
    foreach my $run_id (keys %forward_input_files)
    {
	if (not defined $reverse_input_files{$run_id})
	{
	    die "ERROR: reverse read file not detected for forward read file '$forward_input_files{$run_id}'";
	}
    }
    
    foreach my $run_id (keys %reverse_input_files)
    {
	if (not defined $forward_input_files{$run_id})
	{
	    die "ERROR: forward read file not detected for reverse read file '$reverse_input_files{$run_id}'";
	}
    }
    
    # look up station number, size fraction, depth, etc., for input read files, and determine output file paths for 
    # those that should be included (there will be a single pair of output files for each combination of
    # station number, size fraction, and depth)
    my %output_file_base_names = ();

    # to keep track of which input files have associated information in the info file
    my %run_ids_found_in_info = ();
    
    open(INFO, $args{$INFO_OPTION}) || die "ERROR: could not open file '$args{$INFO_OPTION}' for read";

    my $info_header = <INFO>;

    my %input_column_headers =
	&Table::get_column_header_indices([$ENA_RUN_ID_COLUMN, $ENA_TARA_STATION_COLUMN, $ENA_TARA_SIZE_FRACTION_COLUMN,
					   $ENA_TARA_DEPTH_COLUMN, $ENA_TARA_INSTRUMENT_MODEL_COLUMN,
					   $ENA_TARA_LIBRARY_LAYOUT_COLUMN],
					  $info_header);

    my $row_count = 1;

    while (<INFO>)
    {
	chomp;

	$row_count++;

	my @columns = split("\t");

	my ($run_id, $station, $size_fraction, $depth, $instrument_model, $library_layout) =
	    ($columns[$input_column_headers{$ENA_RUN_ID_COLUMN}],
	     $columns[$input_column_headers{$ENA_TARA_STATION_COLUMN}],
	     $columns[$input_column_headers{$ENA_TARA_SIZE_FRACTION_COLUMN}],
	     $columns[$input_column_headers{$ENA_TARA_DEPTH_COLUMN}],
	     $columns[$input_column_headers{$ENA_TARA_INSTRUMENT_MODEL_COLUMN}],
	     $columns[$input_column_headers{$ENA_TARA_LIBRARY_LAYOUT_COLUMN}]);
	
	if ((not defined $run_id) || (not defined $station) || (not defined $size_fraction) || (not defined $depth) ||
	    (not defined $instrument_model) || (not defined $library_layout))
	{
	    die "ERROR: in info file '$args{$INFO_OPTION}', row $row_count missing required data";
	}

	$run_ids_found_in_info{$run_id} = 1;
	
	if (defined $forward_input_files{$run_id} && defined $SIZE_FRACTIONS_TO_INCLUDE{$size_fraction} &&
	    defined $DEPTHS_TO_INCLUDE{$depth} && defined $INSTRUMENT_MODELS_TO_INCLUDE{$instrument_model} &&
	    defined $LIBRARY_LAYOUTS_TO_INCLUDE{$library_layout})
	{
	    my (undef, $station_number) = split($TARA_SAMPLE_NAME_DELIMITER, $station);
	    
	    my $output_file_base_name = &Cwd::abs_path($args{$OUTPUT_OPTION}) . $DIRECTORY_DELIMITER .
		join($TARA_SAMPLE_NAME_DELIMITER, ($station_number, $size_fraction, $depth));
	    
	    # associate input files with output files (input files with the same combination of station number,
	    # size fraction and depth will share the same output file)
	    $output_file_base_names{$output_file_base_name}->{$run_id} = 1;
	}
    }
    
    close INFO || die "ERROR: could not close file '$args{$INFO_OPTION}' after read";

    # ensure that every input run identifier was listed in the info file
    foreach my $run_id (keys %forward_input_files)
    {
	if (not defined $run_ids_found_in_info{$run_id})
	{
	    die "ERROR: run identifier '$run_id' for input read file '$forward_input_files{$run_id}' not found in info file " .
		"'$args{$INFO_OPTION}'";
	}
    }

    # if the file specified in -$COUNTS_OPTION exists, remove it if -$FORCE_OPTION was specified (otherwise this may be
    # a resumed run, so the file should simply be appended by each individual script)
    if (-e $args{$COUNTS_OPTION})
    {
	if ($args{$FORCE_OPTION})
	{
	    print STDOUT "Counts file '$args{$COUNTS_OPTION}' exists, removing\n";
	    
	    if (not $args{$TEST_OPTION})
	    {
		unlink $args{$COUNTS_OPTION} || die "ERROR: could not remove file '$args{$COUNTS_OPTION}'";
	    }
	}
    }
    
    my %jobs_on_cluster = &Qsub::get_jobs_on_cluster($args{$TEST_OPTION} || 0);
    
    my $script_unique_id = &Qsub::generate_unique_id();
    my $job_counter = 0;

    # launch individual Perl scripts to screen input files for low complexity sequences and output passing reads
    foreach my $output_file_base_name (sort keys %output_file_base_names)
    {
	my @directory_tokens = split($DIRECTORY_DELIMITER, $output_file_base_name);

	my $station_fraction_depth = pop @directory_tokens;
	
	my ($station_number, $size_fraction, $depth) = split($TARA_SAMPLE_NAME_DELIMITER, $station_fraction_depth);

	print STDOUT "--- station number: $station_number size fraction: $size_fraction depth: $depth ---\n";

	if (not $args{$SPLIT_OPTION})
	{
	    my $output_file = $output_file_base_name . $COMPRESSED_FASTA_EXTENSION;
	    
	    if (-e $output_file && (not $args{$FORCE_OPTION}))
	    {
		print STDOUT "Skipping, output file '$output_file' already exists and option '-$FORCE_OPTION' not supplied\n";
		
		next;
	    }
	}
	else
	{
	    my $first_output_file = $output_file_base_name . sprintf(".%04d", 1) . $COMPRESSED_FASTA_EXTENSION;
	    
	    if (-e $first_output_file && (not $args{$FORCE_OPTION}))
	    {
		print STDOUT "Skipping, first split output file '$first_output_file' already exists and option " .
		    "'-$FORCE_OPTION' not supplied\n";
		
		next;
	    }
	}

	my @forward_file_list = ();
	my @reverse_file_list = ();
	
	# filter and print input files in sorted order, so the output files are deterministic
	foreach my $run_id (sort keys %{$output_file_base_names{$output_file_base_name}})
	{
	    push(@forward_file_list, &Cwd::abs_path($forward_input_files{$run_id}));
	    push(@reverse_file_list, &Cwd::abs_path($reverse_input_files{$run_id}));
	}

	my @prepare_reads_command = ($PREPARE_ENA_READS_SCRIPT_PATH,
				     "-forward", join(",", @forward_file_list),
				     "-reverse", join(",", @reverse_file_list),
				     "-$OUTPUT_OPTION", $output_file_base_name,
				     "-$COUNTS_OPTION", &Cwd::abs_path($args{$COUNTS_OPTION}),
				     "-$SPLIT_OPTION", $args{$SPLIT_OPTION} || 0,
				     "-$HEAD_OPTION", $args{$HEAD_OPTION} || 0,
				     $args{$FORCE_OPTION} ? "-$FORCE_OPTION" : "",
				     $args{$TEST_OPTION} ? "-$TEST_OPTION" : "");

	my $prepare_reads_command = join(" ", @prepare_reads_command);

	my $job_name = "pr" . $station_fraction_depth;
	
	if (defined $jobs_on_cluster{$job_name})
	{
	    print STDOUT "Skipping, job '$job_name' already on queue\n";
	    
	    next;
	}
	
	my $job_unique_id = $script_unique_id . "." . $job_counter;
	
	$job_counter++;
	
	print STDOUT "qsub $prepare_reads_command\n";
	
	# launch with qsub
	&Qsub::submit_job($job_unique_id, $prepare_reads_command, $queue_to_use, $job_name, 0,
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
Syntax: $0 -$INPUT_OPTION <dir> -$OUTPUT_OPTION <dir> -$INFO_OPTION <txt> -$COUNTS_OPTION <txt> [-$SPLIT_OPTION <int>] [-$HEAD_OPTION <int>] [-$EXTENSION_OPTION <ext>] [-$QUEUE_OPTION <queue>] [-$LIMIT_OPTION <int>] [-$FORCE_OPTION] [-$TEST_OPTION]

Combine gzipped FASTQ reads from the same sample (= station + size fraction + depth)
into a single output FASTA file, with consecutive records for paired
reads. Forward file suffix is '$FORWARD_READ_SUFFIX' and reverse '$REVERSE_READ_SUFFIX'.

Launches one separate Perl script via qsub per sample:
$PREPARE_ENA_READS_SCRIPT_PATH

Filter out low-complexity reads with DUST as implemented in
prinseq-lite.pl version 0.20.4 (http://prinseq.sourceforge.net;
Schmieder and Edwards 2011 DOI 10.1093/bioinformatics/btr026). Discard
unpaired reads after filtering.

Prepare reads from the following size fractions:
@TARA_SIZE_FRACTIONS_TO_INCLUDE

And the following depths:
@TARA_DEPTHS_TO_INCLUDE

For the following instrument models/library layouts:
@TARA_INSTRUMENT_MODELS_TO_INCLUDE / @TARA_LIBRARY_LAYOUTS_TO_INCLUDE
    
Low-complexity cutoff for DUST: $PRINSEQ_LOW_COMPLEXITY_CUTOFF

Required columns in '-$INFO_OPTION' tab-delimited text file:
$ENA_RUN_ID_COLUMN, $ENA_TARA_STATION_COLUMN, $ENA_TARA_SIZE_FRACTION_COLUMN, $ENA_TARA_DEPTH_COLUMN,
$ENA_TARA_INSTRUMENT_MODEL_COLUMN, $ENA_TARA_LIBRARY_LAYOUT_COLUMN

    -$HELP_OPTION : print this message
    -$INPUT_OPTION : input reads directory
    -$OUTPUT_OPTION : output reads directory
    -$INFO_OPTION : input file translating read file names to stations, size fractions, depths,
            instrument models and library layouts
    -$COUNTS_OPTION : output file for information on number of reads processed and filtered
    -$SPLIT_OPTION : split output files, with the specified maximum number of reads per file
    -$HEAD_OPTION : only print this many reads per output file
    -$EXTENSION_OPTION : extension for input FASTQ files (default $COMPRESSED_FASTQ_EXTENSION)
    -$QUEUE_OPTION : queue for qsub submission (default $QSUB_DEFAULT_QUEUE_NAME)
    -$LIMIT_OPTION : only launch this many jobs
    -$FORCE_OPTION : overwrite output files, if they exist
    -$TEST_OPTION : do not launch commands or write files, only print what would have run
   
HELP

    print STDERR $HELP;
}

&main();
