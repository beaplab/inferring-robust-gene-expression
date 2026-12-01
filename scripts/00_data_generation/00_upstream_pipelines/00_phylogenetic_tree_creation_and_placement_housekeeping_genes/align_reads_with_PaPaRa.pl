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
use Constants qw ($DIRECTORY_DELIMITER $GZIP_EXECUTABLE_PATH $PAPARA_EXECUTABLE_PATH @PAPARA_ARGUMENTS
                  $PAPARA_ALIGNMENT_OUTPUT_PREFIX @PAPARA_OUTPUT_FILE_PREFIXES $GZIP_FILE_EXTENSION
                  $GUNZIP_EXECUTABLE_PATH $PAPARA_DEFAULT_THREADS);

# names of command line options
my $HELP_OPTION = 'help';
my $READS_OPTION = 'reads';
my $ALIGNMENT_OPTION = 'alignment';
my $TREE_OPTION = 'tree';
my $OUTPUT_OPTION = 'output';
my $RETAIN_OPTION = 'retain';
my $THREADS_OPTION = 'threads';
my $FORCE_OPTION = 'force';
my $TEST_OPTION = 'test';

# types for command line options; see 'Getopt::Long' Perl documentation for information on option types
my %OPTION_TYPES = ($HELP_OPTION => '',
		    $READS_OPTION => '=s',
		    $ALIGNMENT_OPTION => '=s',
		    $TREE_OPTION => '=s',
		    $OUTPUT_OPTION => '=s',
		    $RETAIN_OPTION => '!',
		    $THREADS_OPTION => '=i',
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

    foreach my $file ($args{$READS_OPTION}, $args{$ALIGNMENT_OPTION}, $args{$TREE_OPTION})
    {
	if ((not -e $file) || -z $file)
	{
	    die "ERROR: input file '$file' does not exist or is zero size";
	}
    }

    if ($args{$OUTPUT_OPTION} !~ /(.*?)$GZIP_FILE_EXTENSION$/o)
    {
	die "ERROR: output file name '$args{$OUTPUT_OPTION}' must have '$GZIP_FILE_EXTENSION' extension";
    }

    my $output_file_basename = $1;
    
    if (-e $args{$OUTPUT_OPTION} && (not -z $args{$OUTPUT_OPTION}) && (not $args{$FORCE_OPTION}))
    {
	print STDOUT "Output file '$args{$OUTPUT_OPTION}' exists and '-$FORCE_OPTION' was not specified\n";

	exit;
    }	    

    # retrieve the input record names, to be able to separate them in the PaPaRa output file; the alignment is in
    # relaxed PHYLIP format
    my %input_record_names = ();
    
    open(INPUT_ALIGNMENT, $args{$ALIGNMENT_OPTION}) || die "could not open file '$args{$ALIGNMENT_OPTION}' for read";

    my $input_alignment_header = <INPUT_ALIGNMENT>;

    chomp $input_alignment_header;
    
    if ($input_alignment_header !~ /(\d+)\s+(\d+)/)
    {
	die "ERROR: could not parse relaxed PHYLIP-format input header '$input_alignment_header' in file '$args{$ALIGNMENT_OPTION}'";
    }

    my ($number_input_records, $input_alignment_length) = ($1, $2);

    while (<INPUT_ALIGNMENT>)
    {
	chomp;

	my ($record_name, $sequence) = split(/\s+/);

	if (length($sequence) != $input_alignment_length)
	{
	    die "ERROR: in file '$args{$ALIGNMENT_OPTION}', for record '$record_name', sequence length " . length($sequence) .
		" != alignment length $input_alignment_length";
	}
	
	$input_record_names{$record_name} = 1;
    }
    
    close INPUT_ALIGNMENT || die "ERROR: could not close file '$args{$ALIGNMENT_OPTION}' after read";

    if (scalar(keys %input_record_names) != $number_input_records)
    {
	die "ERROR: in alignment '$args{$ALIGNMENT_OPTION}', number of records in PHYLIP header $number_input_records != " .
	    "number of sequences with records " . scalar(keys %input_record_names);
    }
    
    # parse the output file path for its directory name in order to determine working directory; use the output file name
    # without the gzip extension so that PaPaRa intermediate files (which are uncompressed) do not have the gzip extension
    my @directory_tokens = split($DIRECTORY_DELIMITER, $output_file_basename);

    my $reads_file_name = pop @directory_tokens;

    my $output_directory = join($DIRECTORY_DELIMITER, @directory_tokens);
    
    print STDOUT "--- $reads_file_name ---\n";

    my $reads_path_to_use = $args{$READS_OPTION};
    my $reads_file_gzipped = 0;

    # if input reads file is gzipped, uncompress before running PaPaRa
    if ($args{$READS_OPTION} =~ /^(.*?)\Q$GZIP_FILE_EXTENSION\E$/)
    {
	$reads_path_to_use = $1;

	my @gunzip_command = ($GUNZIP_EXECUTABLE_PATH, $args{$READS_OPTION});
	my $gunzip_command = join(" ", @gunzip_command);

	print STDOUT $gunzip_command . "\n";
	
	if (not $args{$TEST_OPTION})
	{
	    &IPC::Run::run(\@gunzip_command) || die "ERROR: could not run '$gunzip_command': $?";
	}
	
	$reads_file_gzipped = 1;
    }

    print STDOUT "cd $output_directory\n";
    
    chdir $output_directory || die "ERROR: could not change directory to '$output_directory'";
    
    # run PaPaRa to align reads
    my @papara_command = ($PAPARA_EXECUTABLE_PATH,
			  @PAPARA_ARGUMENTS,
			  "-j", $args{$THREADS_OPTION} || $PAPARA_DEFAULT_THREADS,
			  "-t", $args{$TREE_OPTION},
			  "-s", $args{$ALIGNMENT_OPTION},
			  "-q", $reads_path_to_use,
			  "-n", $reads_file_name);
    
    my $papara_command = join(" ", @papara_command);
    
    print STDOUT "$papara_command\n";
    
    if ($args{$TEST_OPTION})
    {
	exit;
    }

    &IPC::Run::run(\@papara_command) || die "ERROR: could not run '$papara_command': $?";

    # if input reads file was gzipped, compress again after running PaPaRa
    if ($reads_file_gzipped)
    {
    	my @gzip_command = ($GZIP_EXECUTABLE_PATH, $reads_path_to_use);
	my $gzip_command = join(" ", @gzip_command);

	print STDOUT $gzip_command . "\n";
	
	&IPC::Run::run(\@gzip_command) || die "ERROR: could not run '$gzip_command': $?";
    }

    # convert the PaPaRa output file, in PHYLIP format and containing both the initial alignment and the aligned reads,
    # to a FASTA-formatted file with only the aligned reads
    my $papara_alignment_file = $output_directory . $DIRECTORY_DELIMITER . $PAPARA_ALIGNMENT_OUTPUT_PREFIX .
	$reads_file_name;
    
    print STDOUT "convert $papara_alignment_file to $args{$OUTPUT_OPTION}\n";
    
    open(PAPARA_ALIGNMENT, $papara_alignment_file) || die "ERROR: could not open file '$papara_alignment_file' for read";
    open(OUTPUT, "| $GZIP_EXECUTABLE_PATH -c > $args{$OUTPUT_OPTION}") || die "ERROR: could not open file " .
	"'$args{$OUTPUT_OPTION}' for gzipped write";

    my $papara_alignment_header = <PAPARA_ALIGNMENT>;

    chomp $papara_alignment_header;
    
    if ($papara_alignment_header !~ /(\d+)\s+(\d+)/)
    {
	die "ERROR: could not parse relaxed PHYLIP-format input header '$papara_alignment_header' in file " .
	    "'$papara_alignment_file'";
    }

    my ($number_papara_records, $papara_alignment_length) = ($1, $2);

    my $record_counter = 0;
    
    while (<PAPARA_ALIGNMENT>)
    {
	chomp;

	my ($record_name, $sequence) = split(/\s+/);

	if (length($sequence) != $papara_alignment_length)
	{
	    die "ERROR: in file '$papara_alignment_file', for record '$record_name', sequence length " . length($sequence) .
		" != alignment length $papara_alignment_length";
	}

	if (not defined $input_record_names{$record_name})
	{
	    print OUTPUT ">" . $record_name . "\n";
	    print OUTPUT $sequence . "\n";
	}
	
	$record_counter++;
    }
    
    if ($record_counter != $number_papara_records)
    {
	die "ERROR: in alignment '$papara_alignment_file', number of records in PHYLIP header $number_papara_records != " .
	    "number of sequences with records $record_counter";
    }

    close PAPARA_ALIGNMENT || die "ERROR: could not close file '$papara_alignment_file' after read";
    close OUTPUT || die "ERROR: could not close file '$args{$OUTPUT_OPTION}' after gzipped write";
    
    # remove the intermediate PaPaRa output files, unless otherwise specified
    if (not $args{$RETAIN_OPTION})
    {
	foreach my $file_prefix (@PAPARA_OUTPUT_FILE_PREFIXES)
	{
	    my $output_file = $output_directory . $DIRECTORY_DELIMITER . $file_prefix . $reads_file_name;

	    print STDOUT "rm $output_file\n";
	    
	    unlink $output_file || die "ERROR: could not remove PaPaRa output file '$output_file': $!";
	}
    }
}

sub help
{
    my $HELP = <<HELP;
Syntax: $0 -$READS_OPTION <fasta> -$ALIGNMENT_OPTION <phylip> -$TREE_OPTION <tree> -$OUTPUT_OPTION <fasta> [-$RETAIN_OPTION] [-$THREADS_OPTION <int>] [-$FORCE_OPTION] [-$TEST_OPTION]

Run PaPaRa to align reads in '-$READS_OPTION' to the alignment in
'-$ALIGNMENT_OPTION' using the tree in '-$TREE_OPTION'. Query reads
are in FASTA format and may be uncompressed or gzipped (with
$GZIP_FILE_EXTENSION extension).

Parse the output alignment from PaPaRa to convert it to FASTA format
and to remove the records from the input alignment in
'-$ALIGNMENT_OPTION' (for input to EPA-ng). Output FASTA files are gzipped.

PaPaRa executable: $PAPARA_EXECUTABLE_PATH
PaPaRa arguments: @PAPARA_ARGUMENTS

The file in '-$ALIGNMENT_OPTION' should be in relaxed PHYLIP
format. Record names and sequences should not contain spaces.

    -$HELP_OPTION : print this message
    -$READS_OPTION : file of reads to be aligned, in FASTA format
    -$ALIGNMENT_OPTION : alignment file, in relaxed PHYLIP format
    -$TREE_OPTION : tree file, in Newick format
    -$OUTPUT_OPTION : output file for gzipped, PaPaRa-aligned query reads (must have '$GZIP_FILE_EXTENSION' extension)
    -$RETAIN_OPTION : do not delete intermediate PaPaRa output files
    -$THREADS_OPTION : number of threads to use for PaPaRa run (default $PAPARA_DEFAULT_THREADS)
    -$FORCE_OPTION : re-run even if previous PaPaRa output exists (otherwise exit)
    -$TEST_OPTION : do not launch commands or write files, only print what would have run
   
HELP

    print STDERR $HELP;
}

&main();
