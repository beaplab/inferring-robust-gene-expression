#!/usr/bin/env perl

use warnings;
use strict;

# in order to search for modules in the directory where this script is located
use File::Basename;
use Cwd;
use lib dirname (&Cwd::abs_path(__FILE__));

# modules in this distribution
use GetOptions;
use Constants qw ($DIRECTORY_DELIMITER $DEFAULT_INPUT_FASTA_EXTENSION $TARA_SAMPLE_NAME_DELIMITER
                  $GAPPA_MULTIPLICITY_WEIGHT_SPECIFIER);

# names of command line options
my $HELP_OPTION = 'help';
my $INPUT_OPTION = 'input';
my $OUTPUT_OPTION = 'output';
my $GENE_OPTION = 'gene';
my $STATION_OPTION = 'station';
my $SIZE_FRACTION_OPTION = 'fraction';
my $DEPTH_OPTION = 'depth';
my $EXTENSION_OPTION = 'extension';

# types for command line options; see 'Getopt::Long' Perl documentation for information on option types
my %OPTION_TYPES = ($HELP_OPTION => '',
		    $INPUT_OPTION => '=s',
		    $OUTPUT_OPTION => '=s',
		    $GENE_OPTION => '!',
		    $STATION_OPTION => '!',
		    $SIZE_FRACTION_OPTION => '!',
		    $DEPTH_OPTION => '!',
		    $EXTENSION_OPTION => '=s');

sub main 
{
    my %args = &GetOptions::get_options(\%OPTION_TYPES);

    if ($args{$HELP_OPTION} || (not ($args{$INPUT_OPTION} && $args{$OUTPUT_OPTION})))
    {
	&help();
	exit;
    }

    my $extension_to_use = $args{$EXTENSION_OPTION} || $DEFAULT_INPUT_FASTA_EXTENSION;

    opendir(INPUT_DIR, $args{$INPUT_OPTION}) || die "ERROR: could not open directory '$args{$INPUT_OPTION}' for read";

    my @gene_names = readdir(INPUT_DIR);
    
    closedir INPUT_DIR || die "ERROR: could not close directory '$args{$INPUT_OPTION}' after read";

    open(OUTPUT, ">", $args{$OUTPUT_OPTION}) || die "ERROR: could not open '$args{$OUTPUT_OPTION}' for write";

    my %read_counts = ();
    
    # process subdirectories in sorted order (case insensitive), to make it easy to follow progress
    foreach my $gene_name (sort { lc($a) cmp lc($b) } @gene_names)
    {
	my $input_directory = $args{$INPUT_OPTION} . $DIRECTORY_DELIMITER . $gene_name;
	
	if ((not -d $input_directory) || $gene_name eq "." || $gene_name eq "..")
	{
	    next;
	}
	
	print STDOUT "--- $gene_name ---\n";

	opendir(SUBDIR, $input_directory) || die "ERROR: could not open directory '$input_directory' for read";

	foreach my $input_file_name (readdir(SUBDIR))
	{
	    if ($input_file_name !~ /(.*?)$extension_to_use$/o)
	    {
		next;
	    }

	    my $input_file_basename = $1;

	    my ($station, $size_fraction, $depth) = split($TARA_SAMPLE_NAME_DELIMITER, $input_file_basename);

	    my @output_keys = ();

	    if ($args{$GENE_OPTION})
	    {
		push(@output_keys, $gene_name);
	    }

	    if ($args{$STATION_OPTION})
	    {
		push(@output_keys, $station);
	    }

	    if ($args{$SIZE_FRACTION_OPTION})
	    {
		push(@output_keys, $size_fraction);
	    }

	    if ($args{$DEPTH_OPTION})
	    {
		push(@output_keys, $depth);
	    }

	    my $output_keys = join("\t", @output_keys);

	    if (not scalar(@output_keys))
	    {
		$output_keys = "---";
	    }
	    
	    if (not defined $read_counts{$output_keys})
	    {
		$read_counts{$output_keys} = 0;
	    }

	    my $input_file_path = $input_directory . $DIRECTORY_DELIMITER . $input_file_name;
	    
	    open(INPUT, $input_file_path) || die "ERROR: could not open file '$input_file_path' for read";

	    while (<INPUT>)
	    {
		if (/^>.*$GAPPA_MULTIPLICITY_WEIGHT_SPECIFIER([0-9.]+)/)
		{
		    $read_counts{$output_keys} += $1;
		}
	    }
	    
	    close INPUT || die "ERROR: could not close file '$input_file_path' after read";
	}
	
	closedir SUBDIR || die "ERROR: could not close directory '$input_directory' after read";
	
    }

    my @output_columns = ();

    foreach my $option ($GENE_OPTION, $STATION_OPTION, $SIZE_FRACTION_OPTION, $DEPTH_OPTION)
    {
	if ($args{$option})
	{
	    push(@output_columns, ucfirst($option));
	}
    }
    
    push(@output_columns, "Fragment_Count");

    print OUTPUT join("\t", @output_columns) . "\n";

    if (defined $read_counts{"---"})
    {
	print OUTPUT $read_counts{"---"} . "\n";
    }
    else
    {
	foreach my $output_keys (sort { lc($a) cmp lc($b) } keys %read_counts)
	{
	    print OUTPUT join("\t", ($output_keys, $read_counts{$output_keys})) . "\n";
	}
    }
    
    close OUTPUT || die "could not close '$args{$OUTPUT_OPTION}' after write";
}

sub help
{
    my $format = join($TARA_SAMPLE_NAME_DELIMITER, ("Station", "Fraction", "Depth"));

    my $HELP = <<HELP;
Syntax: $0 -$INPUT_OPTION <dir> -$OUTPUT_OPTION <dir> [-$GENE_OPTION] [-$STATION_OPTION] [-$SIZE_FRACTION_OPTION] [-$DEPTH_OPTION] [-$EXTENSION_OPTION <ext>]

Count reads mapped in subdirectories of '-$INPUT_OPTION', each
containing FASTA files of reads mapped to a gene.

By default, produce counts for all FASTA files combined. By specifying
one or more of '-$GENE_OPTION', '-$STATION_OPTION',
'-$SIZE_FRACTION_OPTION' and '-$DEPTH_OPTION', output counts will be
separated as appropriate. For example, if '-$GENE_OPTION' is
specified, output counts will be separated by gene.

For the '-$STATION_OPTION', '-$SIZE_FRACTION_OPTION' and
'-$DEPTH_OPTION' options, expects Tara Oceans-formatted sample names
in the format: $format

Takes into account the weights assigned by the read mapping process
(downweighting multiple mappings and paired reads from the same
fragment), which may result in fractional read counts.

    -$HELP_OPTION : print this message
    -$INPUT_OPTION : input directory, with one subdirectory per gene
    -$OUTPUT_OPTION : output tab-delimited text file (overwrites existing file)
    -$GENE_OPTION : separate results by gene (= subdirectory)
    -$STATION_OPTION : separate results by Tara Oceans sampling station
    -$SIZE_FRACTION_OPTION : separate results by Tara Oceans organismal size fraction
    -$DEPTH_OPTION : separate results by Tara Oceans sampling depth
    -$EXTENSION_OPTION : extension for input files (default $DEFAULT_INPUT_FASTA_EXTENSION)

HELP

    print STDERR $HELP;
}

&main();
