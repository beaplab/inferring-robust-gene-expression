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
use Constants qw ($DIRECTORY_DELIMITER $GAPPA_EXECUTABLE_PATH $GAPPA_DEFAULT_THREADS $GZIP_EXECUTABLE_PATH
                  $DEFAULT_INPUT_FASTA_EXTENSION $JPLACE_EXTENSION $GZIP_FILE_EXTENSION);

# names of command line options
my $HELP_OPTION = 'help';
my $JPLACES_OPTION = 'jplaces';
my $FASTA_OPTION = 'fasta';
my $OUTPUT_OPTION = 'output';
my $THREADS_OPTION = 'threads';
my $LIMIT_OPTION = 'limit';
my $FORCE_OPTION = 'force';
my $TEST_OPTION = 'test';

# types for command line options; see 'Getopt::Long' Perl documentation for information on option types
my %OPTION_TYPES = ($HELP_OPTION => '',
		    $JPLACES_OPTION => '=s',
		    $FASTA_OPTION => '=s',
		    $OUTPUT_OPTION => '=s',
		    $THREADS_OPTION => '=i',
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

    my $job_counter = 0;

    opendir(JPLACES_DIR, $args{$JPLACES_OPTION}) || die "ERROR: could not open directory '$args{$JPLACES_OPTION}' for read";

    my @jplace_file_names = readdir(JPLACES_DIR);
    
    closedir JPLACES_DIR || die "ERROR: could not close directory '$args{$JPLACES_OPTION}' after read";

    # process files in sorted order (case insensitive), to make it easy to follow progress
    foreach my $jplace_file_name (sort { lc($a) cmp lc($b) } @jplace_file_names)
    {
	if ($jplace_file_name !~ /(.*?)\Q$JPLACE_EXTENSION\E$/o)
	{
	    next;
	}

	my $base_file_name = $1;
	
	print STDOUT "--- $base_file_name ---\n";

	my $jplace_file_path = $args{$JPLACES_OPTION} . $DIRECTORY_DELIMITER . $jplace_file_name;
	my $fasta_file_path = $args{$FASTA_OPTION} . $DIRECTORY_DELIMITER . $base_file_name . $DEFAULT_INPUT_FASTA_EXTENSION;

	my $output_file_path = $args{$OUTPUT_OPTION} . $DIRECTORY_DELIMITER . $jplace_file_name;
	my $compresed_output_file_path = $output_file_path . $GZIP_FILE_EXTENSION;
	
	my @multiplicity_command = ($GAPPA_EXECUTABLE_PATH,
				    "edit", "multiplicity",
				    "--threads", $threads_to_use,
				    "--jplace-path", &Cwd::abs_path($jplace_file_path),
				    "--fasta-path", &Cwd::abs_path($fasta_file_path),
				    "--out-dir", &Cwd::abs_path($args{$OUTPUT_OPTION}));

	my $skip_file = 0;
	
	foreach my $file_path ($output_file_path, $compresed_output_file_path)
	{
	    if (-e $file_path && (not -z $file_path))
	    {
		if (not $args{$FORCE_OPTION})
		{
		    print STDOUT "Output file '$file_path' exists and is non-zero size, skipping\n";

		    $skip_file = 1;
		}
		else
		{
		    print STDOUT "Output file '$file_path' exists and is non-zero size, existing file will be " .
			"overwritten\n";
		    
		    push(@multiplicity_command, "--allow-file-overwriting");
		}

		last;
	    }
	}

	if ($skip_file)
	{
	    next;
	}
	
	my $multiplicity_command = join(" ", @multiplicity_command);
	    
	print STDOUT "$multiplicity_command\n";
	
	$job_counter++;
	
	if (not $args{$TEST_OPTION})
	{
	    &IPC::Run::run(\@multiplicity_command) || die "ERROR: could not run '$multiplicity_command': $?";
	}

	my @gzip_command = ($GZIP_EXECUTABLE_PATH,
			    &Cwd::abs_path($output_file_path));
	
	if (-e $compresed_output_file_path)
	{
	    @gzip_command = ($GZIP_EXECUTABLE_PATH,
			     "--force",
			     &Cwd::abs_path($output_file_path));
	}

	my $gzip_command = join(" ", @gzip_command);
	    
	print STDOUT "\n$gzip_command\n";
	
	if (not $args{$TEST_OPTION})
	{
	    &IPC::Run::run(\@gzip_command) || die "ERROR: could not run '$gzip_command': $?";
	}
	
	if ($args{$LIMIT_OPTION} && $job_counter >= $args{$LIMIT_OPTION})
	{
	    last;
	}
    }

    print STDOUT "\n$job_counter file(s) processed\n";
}

sub help
{
    my $HELP = <<HELP;
Syntax: $0 -$JPLACES_OPTION <dir> -$FASTA_OPTION <dir> -$OUTPUT_OPTION <dir> [-$THREADS_OPTION <int>] [-$LIMIT_OPTION <files>] [-$FORCE_OPTION] [-$TEST_OPTION]

Launch gappa multiplicity via qsub on a set of jplace files in
'-$JPLACES_OPTION', representing reads placed on a gene tree that were
merged using gappa unchunkify. Multiplicities for reads are on the
FASTA headers of the original query files used as input to gappa
chunkify, specified in the '-$FASTA_OPTION' directory.

Input jplace files and FASTA files must be uncompressed. Output files
will be compressed with gzip.

gappa multiplicity adjusts the weights of reads as indicated in their
FASTA headers. For example, a uniquely mapped paired end read would be
given a weight of 0.5 (since it represents one of two sequences from
the same original DNA fragment), whereas a singleton read mapped to 3
different genes would have a weight of 0.33.

gappa executable: $GAPPA_EXECUTABLE_PATH

Skips existing output files corresponding to those in
'-$JPLACES_OPTION'. These files may be uncompressed or gzipped (with
$GZIP_FILE_EXTENSION extension).

    -$HELP_OPTION : print this message
    -$JPLACES_OPTION : input directory of jplace files
    -$FASTA_OPTION : input directory for original (pre-gappa chunkify) FASTA files
    -$OUTPUT_OPTION : output directory
    -$THREADS_OPTION : number of threads per gappa run (default $GAPPA_DEFAULT_THREADS)
    -$LIMIT_OPTION : only process this many files from the '-$JPLACES_OPTION' directory
    -$FORCE_OPTION : re-run even if previous gappa output exists (otherwise skip)
    -$TEST_OPTION : do not launch commands or write files, only print what would have run

HELP

    print STDERR $HELP;
}

&main();
