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
use Table;
use Constants qw ($DIRECTORY_DELIMITER $DEFAULT_INPUT_FASTA_EXTENSION $GENE_NAME_COLUMN $EVOLUTIONARY_MODEL_COLUMN
                  $QSUB_DEFAULT_QUEUE_NAME $RAXMLNG_EXECUTABLE_PATH @RAXMLNG_ARGUMENTS @RAXMLNG_CONSTRAINT_ARGUMENTS
                  $RAXMLNG_DEFAULT_EVOLUTIONARY_MODEL $RAXML_DEFAULT_THREADS $RAXML8_EXECUTABLE_PATH
                  @RAXML8_ARGUMENTS @RAXML8_CONSTRAINT_ARGUMENTS $RAXML8_DEFAULT_EVOLUTIONARY_MODEL $RAXML8_INFO_FILE_PREFIX
                  @RAXML8_OUTPUT_FILE_PREFIXES $DEFAULT_INPUT_TREE_EXTENSION);

# names of command line options
my $HELP_OPTION = 'help';
my $INPUT_OPTION = 'input';
my $OUTPUT_OPTION = 'output';
my $RAXMLNG_OPTION = 'raxmlng';
my $MODELS_OPTION = 'models';
my $CONSTRAINT_OPTION = 'constraint';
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
		    $RAXMLNG_OPTION => '!',
		    $MODELS_OPTION => '=s',
		    $CONSTRAINT_OPTION => '=s',
		    $THREADS_OPTION => '=i',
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

    my %evolutionary_models = ();
    
    if ($args{$MODELS_OPTION})
    {
	open(MODELS, $args{$MODELS_OPTION}) || die "ERROR: could not open file '$args{$MODELS_OPTION}' for read";

	my $models_header = <MODELS>;
	
	my %input_column_headers = &Table::get_column_header_indices([$GENE_NAME_COLUMN, $EVOLUTIONARY_MODEL_COLUMN],
								     $models_header);
	
	my $row_count = 1;
	
	while (<MODELS>)
	{
	    chomp;
	    
	    $row_count++;
	    
	    my @columns = split("\t");
	    
	    my ($gene_name, $evolutionary_model) = ($columns[$input_column_headers{$GENE_NAME_COLUMN}],
						    $columns[$input_column_headers{$EVOLUTIONARY_MODEL_COLUMN}]);
	    
	    if (not (defined $gene_name && defined $evolutionary_model))
	    {
		die "ERROR: row $row_count missing gene name or evolutionary model";
	    }
	    
	    $evolutionary_models{$gene_name} = $evolutionary_model;
	}
	
	close MODELS || die "ERROR: could not close file '$args{$MODELS_OPTION}' after read";
    }

    my %constraint_trees = ();

    if ($args{$CONSTRAINT_OPTION})
    {
	opendir(CONSTRAINT, $args{$CONSTRAINT_OPTION}) || die "ERROR: could not open directory '$args{$CONSTRAINT_OPTION}'";

	foreach my $file (readdir(CONSTRAINT))
	{
	    if ($file =~ /(.*?)\Q$DEFAULT_INPUT_TREE_EXTENSION\E$/o)
	    {
		my $input_file_basename = $1;

		$constraint_trees{$input_file_basename} = &Cwd::abs_path($args{$CONSTRAINT_OPTION} . $DIRECTORY_DELIMITER .
									 $file);
	    }
	}

	closedir CONSTRAINT || die "ERROR: could not close directory '$args{$CONSTRAINT_OPTION}'";
    }
    
    my $threads_to_use = $args{$THREADS_OPTION} || $RAXML_DEFAULT_THREADS;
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

	    # use absolute, not relative path since a symbolic link will be created to the source input file
	    my $source_input_file = &Cwd::abs_path($args{$INPUT_OPTION} . $DIRECTORY_DELIMITER . $file);

	    my $output_directory = &Cwd::abs_path($args{$OUTPUT_OPTION});
	    my $raxml_input_file = $output_directory . $DIRECTORY_DELIMITER . $file;

	    # if RAxML version 8 (the default) is specified, make a directory to house the various
	    # output files that will be created
	    if (not $args{$RAXMLNG_OPTION})
	    {
		$output_directory .= $DIRECTORY_DELIMITER . $input_file_basename;
		$raxml_input_file = $output_directory . $DIRECTORY_DELIMITER . $file;

		my $info_file = $output_directory . $DIRECTORY_DELIMITER . $RAXML8_INFO_FILE_PREFIX .
		    $input_file_basename;
		
		if (not -d $output_directory)
		{
		    print STDOUT "mkdir $output_directory\n";
		    
		    if (not $args{$TEST_OPTION})
		    {
			mkdir $output_directory || die "ERROR: could not create directory '$output_directory'";
		    }
		}
		# if the RAxML information file is present, RAxML has already been run on this input file
		elsif (-e $info_file)
		{
		    # if force was requested, remove all previous output files
		    if ($args{$FORCE_OPTION})
		    {
			foreach my $output_file_prefix (@RAXML8_OUTPUT_FILE_PREFIXES)
			{
			    my $file_to_remove = $output_directory . $DIRECTORY_DELIMITER . $output_file_prefix .
				$input_file_basename;

			    print STDOUT "rm $file_to_remove\n";

			    if (not $args{$TEST_OPTION})
			    {
				unlink $file_to_remove || die "ERROR: could not remove file: '$file_to_remove'";
			    }
			}
		    }
		    else
		    {
			print STDOUT "Skipping '$input_file_basename', RAxML info file in output directory " .
			    "already exists\n";
			next;
		    }
		}
	    }

	    if (not -l $raxml_input_file)
	    {
		my @link_command = ("ln", "-s", $source_input_file, $raxml_input_file);
		my $link_command = join(" ", @link_command);
		
		print STDOUT "$link_command\n";
		
		if (not $args{$TEST_OPTION})
		{
		    &IPC::Run::run(\@link_command) || die "ERROR: could not run '$link_command': $?";
		}
	    }
	    
	    my $evolutionary_model_to_use;

	    if ($args{$MODELS_OPTION})
	    {
		if (not defined $evolutionary_models{$input_file_basename})
		{
		    die "ERROR: '-$MODELS_OPTION' was specified and no model was found for '$input_file_basename'";
		}

		$evolutionary_model_to_use = $evolutionary_models{$input_file_basename};
	    }
	    elsif (not $args{$RAXMLNG_OPTION})
	    {
		$evolutionary_model_to_use = $RAXML8_DEFAULT_EVOLUTIONARY_MODEL;
	    }
	    else
	    {
		$evolutionary_model_to_use = $RAXMLNG_DEFAULT_EVOLUTIONARY_MODEL;
	    }

	    if ($args{$CONSTRAINT_OPTION})
	    {
		if (not defined $constraint_trees{$input_file_basename})
		{
		    die "ERROR: constraint tree for '$input_file_basename' not in directory '$args{$CONSTRAINT_OPTION}'";
		}
	    }
	    
	    my @raxml_command;

	    if (not $args{$RAXMLNG_OPTION})
	    {
		@raxml_command = ($RAXML8_EXECUTABLE_PATH,
				  "-m", $evolutionary_model_to_use,
				  "-s", $raxml_input_file,
				  "-T", $threads_to_use,
				  "-n", $input_file_basename,
				  "-p", int(rand() * 100000));

		if (not $args{$CONSTRAINT_OPTION})
		{
		    push(@raxml_command, (@RAXML8_ARGUMENTS,
					  "-x", int(rand() * 100000)));
		}
		else
		{
		    push(@raxml_command, (@RAXML8_CONSTRAINT_ARGUMENTS,
					  "-g", $constraint_trees{$input_file_basename}));
		}
	    }
	    else
	    {
		@raxml_command = ($RAXMLNG_EXECUTABLE_PATH,
				  "--model", $evolutionary_model_to_use,
				  "--msa", $raxml_input_file,
				  "--threads", $threads_to_use);

		if (not $args{$CONSTRAINT_OPTION})
		{
		    push(@raxml_command, @RAXMLNG_ARGUMENTS);
		}
		else
		{
		    push(@raxml_command, (@RAXMLNG_CONSTRAINT_ARGUMENTS,
					  "--tree-constraint", $constraint_trees{$input_file_basename}));
		}
		
		if ($args{$FORCE_OPTION})
		{
		    push(@raxml_command, "--redo");
		}
	    }

	    my $raxml_command = join(" ", @raxml_command);
	    
	    my $job_name = "rx8" . $input_file_basename;

	    if ($args{$RAXMLNG_OPTION})
	    {
		$job_name = "rxN" . $input_file_basename;
	    }
	    
	    if (defined $jobs_on_cluster{$job_name})
	    {
		print STDOUT "Skipping, job '$job_name' already on queue\n";

		next;
	    }

	    my $job_unique_id = join(".", ($script_unique_id, $job_counter));

	    $job_counter++;

	    print STDOUT "qsub $raxml_command\n";
	    
	    # launch with qsub
	    &Qsub::submit_job($job_unique_id, $raxml_command, $queue_to_use, $job_name,
			      $output_directory, $threads_to_use, 0, $args{$TEST_OPTION});

	    if ($args{$LIMIT_OPTION} && $job_counter >= $args{$LIMIT_OPTION})
	    {
		last;
	    }
	}
    }

    print STDOUT "\n$job_counter job(s) launched\n";
}

sub help
{
    my $HELP = <<HELP;
Syntax: $0 -$INPUT_OPTION <dir> -$OUTPUT_OPTION <dir> [-$RAXMLNG_OPTION] [-$MODELS_OPTION <txt>] [-$CONSTRAINT_OPTION <dir>] [-$THREADS_OPTION <int>] [-$EXTENSION_OPTION <ext>] [-$QUEUE_OPTION <queue>] [-$LIMIT_OPTION <jobs>] [-$FORCE_OPTION] [-$TEST_OPTION]

Launch RAxML on a set of alignments in '-$INPUT_OPTION' via qsub.

If '-$MODELS_OPTION' is specified, required columns:
$GENE_NAME_COLUMN, $EVOLUTIONARY_MODEL_COLUMN

RAxML 8 executable: $RAXML8_EXECUTABLE_PATH
RAxML 8 arguments: @RAXML8_ARGUMENTS
RAxML 8 default evolutionary model: $RAXML8_DEFAULT_EVOLUTIONARY_MODEL

RAxML-NG executable: $RAXMLNG_EXECUTABLE_PATH
RAxML-NG arguments: @RAXMLNG_ARGUMENTS
RAxML-NG default evolutionary model: $RAXMLNG_DEFAULT_EVOLUTIONARY_MODEL

    -$HELP_OPTION : print this message
    -$INPUT_OPTION : input directory with alignments
    -$OUTPUT_OPTION : output directory (will create one subdirectory per input alignment)
    -$RAXMLNG_OPTION : launch RAxML-NG (default RAxML version 8)
    -$MODELS_OPTION : optional tab-delimited spreadsheet with evolutionary models to use
              for each alignment
    -$CONSTRAINT_OPTION : directory containing constraint trees for each alignment, to be
                  passed to RAxML (tree extension "$DEFAULT_INPUT_TREE_EXTENSION")
    -$THREADS_OPTION : number of threads per RAxML run (default $RAXML_DEFAULT_THREADS)
    -$EXTENSION_OPTION : extension for alignment files (default $DEFAULT_INPUT_FASTA_EXTENSION)
    -$QUEUE_OPTION : queue for qsub submission (default $QSUB_DEFAULT_QUEUE_NAME)
    -$LIMIT_OPTION : only launch this many jobs
    -$FORCE_OPTION : force re-running raxml-ng even if previous run exists (default resumes
             previous run)
    -$TEST_OPTION : do not launch commands or write files, only print what would have run

HELP

    print STDERR $HELP;
}

&main();
