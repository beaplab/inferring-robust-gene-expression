#!/usr/bin/env perl

use warnings;
use strict;

# in order to search for modules in the directory where this script is located
use File::Basename;
use Cwd;
use lib dirname (&Cwd::abs_path(__FILE__));

# modules in this distribution
use GetOptions;
use FASTAHeaders;
use Constants qw ($DIRECTORY_DELIMITER $DEFAULT_INPUT_FASTA_EXTENSION);

# names of command line options
my $HELP_OPTION = 'help';
my $INPUT_OPTION = 'input';
my $EXTENSION_OPTION = 'extension';

# types for command line options; see 'Getopt::Long' Perl documentation for information on option types
my %OPTION_TYPES = ($HELP_OPTION => '',
		    $INPUT_OPTION => '=s',
		    $EXTENSION_OPTION => '=s');

sub main 
{
    my %args = &GetOptions::get_options(\%OPTION_TYPES);

    if ($args{$HELP_OPTION} || (not $args{$INPUT_OPTION}))
    {
	&help();
	exit;
    }

    my $extension_to_use = $args{$EXTENSION_OPTION} || $DEFAULT_INPUT_FASTA_EXTENSION;
    
    opendir(INPUT_DIR, $args{$INPUT_OPTION}) || die "ERROR: could not open directory '$args{$INPUT_OPTION}' for read";

    my @files = readdir(INPUT_DIR);
    
    closedir INPUT_DIR || die "ERROR: could not close directory '$args{$INPUT_OPTION}' after read";

    # process files in sorted order (case insensitive), to make it easy to follow progress
    foreach my $file (sort { lc($a) cmp lc($b) } @files)
    {
	if ($file =~ /\Q$extension_to_use\E$/o)
	{
	    my $input_fasta_file = $args{$INPUT_OPTION} . $DIRECTORY_DELIMITER . $file;

	    print STDOUT "--- $file ---\n";

	    open(INPUT, $input_fasta_file) || die "ERROR: could not open file '$input_fasta_file' for read";

	    while (<INPUT>)
	    {
		if (/^>/)
		{
		    &FASTAHeaders::fasta_header_to_sequence_id($_);
		}
	    }
	    
	    close INPUT || die "ERROR: could not close file '$input_fasta_file' after read";
	}
    }
}

sub help
{
    my $HELP = <<HELP;
Syntax: $0 -$INPUT_OPTION <dir> [-$EXTENSION_OPTION <ext>]

Test whether FASTA files in a directory can be successfully parsed for
their gene identifiers.

Exits at the first record name that cannot be parsed.
    
    -$HELP_OPTION : print this message
    -$INPUT_OPTION : directory of FASTA files
    -$EXTENSION_OPTION : extension for input files (default $DEFAULT_INPUT_FASTA_EXTENSION)

HELP

    print STDERR $HELP;
}

&main();
