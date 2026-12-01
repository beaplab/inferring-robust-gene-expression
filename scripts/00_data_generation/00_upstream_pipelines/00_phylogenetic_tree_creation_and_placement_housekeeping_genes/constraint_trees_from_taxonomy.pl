#!/usr/bin/env perl

use warnings;
use strict;

# in order to search for modules in the directory where this script is located
use File::Basename;
use Cwd;
use lib dirname (&Cwd::abs_path(__FILE__));

# modules in this distribution
use GetOptions;
use Constants qw ($DIRECTORY_DELIMITER $DEFAULT_INPUT_FASTA_EXTENSION $OUTPUT_TREE_EXTENSION $TAXONOMIC_LINEAGE_DELIMITER
                  $FASTA_HEADER_TAXON_SEQUENCE_ID_SEPARATOR);

# names of command line options
my $HELP_OPTION = 'help';
my $INPUT_OPTION = 'input';
my $OUTPUT_OPTION = 'output';
my $TAXONOMY_OPTION = 'taxonomy';
my $INTERNAL_OPTION = 'internal';
my $EXTENSION_OPTION = 'extension';
my $LIMIT_OPTION = 'limit';
my $TEST_OPTION = 'test';
my $FORCE_OPTION = 'force';

# types for command line options; see 'Getopt::Long' Perl documentation for information on option types
my %OPTION_TYPES = ($HELP_OPTION => '',
		    $INPUT_OPTION => '=s',
		    $OUTPUT_OPTION => '=s',
		    $TAXONOMY_OPTION => '=s',
		    $INTERNAL_OPTION => '!',
		    $EXTENSION_OPTION => '=s',
		    $LIMIT_OPTION => '!',
		    $TEST_OPTION => '!',
		    $FORCE_OPTION => '!');

sub main 
{
    my %args = &GetOptions::get_options(\%OPTION_TYPES);

    if ($args{$HELP_OPTION} || (not ($args{$INPUT_OPTION} && $args{$OUTPUT_OPTION} && $args{$TAXONOMY_OPTION})))
    {
	&help();
	exit;
    }

    my $extension_to_use = $args{$EXTENSION_OPTION} || $DEFAULT_INPUT_FASTA_EXTENSION;

    # parse and record lineage information for each species
    my %lineages_by_species = ();
    
    open(TAXONOMY, $args{$TAXONOMY_OPTION}) || die "ERROR: could not open file '$args{$TAXONOMY_OPTION}' for read";

    while (<TAXONOMY>)
    {
	chomp;
	
	my ($species_name, $lineage) = split("\t");

	if (defined $lineages_by_species{$species_name} && $lineages_by_species{$species_name} ne $lineage)
	{
	    die "ERROR: two different lineages for the same species '$species_name': '$lineages_by_species{$species_name}' and " .
		"'$lineage'";
	}

	$lineages_by_species{$species_name} = $lineage;
    }
    
    close TAXONOMY || die "ERROR: could not close file '$args{$TAXONOMY_OPTION}' after read";

    # retrieve the species names from each FASTA file, then output a constraint tree built from the taxonomic lineages
    # of those species
    opendir(INPUT_DIR, $args{$INPUT_OPTION}) || die "ERROR: could not open directory '$args{$INPUT_OPTION}' for read";

    my @files = readdir(INPUT_DIR);
    
    closedir INPUT_DIR || die "ERROR: could not close directory '$args{$INPUT_OPTION}' after read";

    my $files_processed = 0;
    
    # process files in sorted order (case insensitive), to make it easy to follow progress
    foreach my $file (sort { lc($a) cmp lc($b) } @files)
    {
	if ($file !~ /(.*?)\Q$extension_to_use\E$/o)
	{
	    next;
	}
	
	my $gene_name = $1;
	
	print STDOUT "--- $gene_name ---\n";
	
	my $input_fasta_file = $args{$INPUT_OPTION} . $DIRECTORY_DELIMITER . $file;
	
	my $output_tree_file = $args{$OUTPUT_OPTION} . $DIRECTORY_DELIMITER . $gene_name . $OUTPUT_TREE_EXTENSION;
	
	if (-e $output_tree_file && (not -z $output_tree_file) && (not $args{$FORCE_OPTION}))
	{
	    print STDOUT "Skipping '$gene_name', output file '$output_tree_file' already exists\n";
	    
	    next;
	}

	open(INPUT, $input_fasta_file) || die "ERROR: could not open file '$input_fasta_file' for read";

	# hash structure that will store the lineage information for the species in this fasta file
	my %lineages = ();

	my $species_counter = 0;
	
	while (<INPUT>)
	{
	    chomp;
	    
	    if (/^>(.*)/)
	    {
		my $record_name = $1;
		
		if ($record_name !~ /$FASTA_HEADER_TAXON_SEQUENCE_ID_SEPARATOR/o)
		{
		    die "ERROR: in file '$input_fasta_file', FASTA header '$record_name' is not delimited by " .
			"'$FASTA_HEADER_TAXON_SEQUENCE_ID_SEPARATOR'";
		}

		my ($species_name, undef) = split($FASTA_HEADER_TAXON_SEQUENCE_ID_SEPARATOR, $record_name);

		if (not defined $lineages_by_species{$species_name})
		{
		    die "ERROR: in file '$input_fasta_file', species name '$species_name' from record '$record_name' not " .
			"in input taxonomy";
		}

		my @lineage = split($TAXONOMIC_LINEAGE_DELIMITER, $lineages_by_species{$species_name});
		
		push(@lineage, $species_name);
		
		&build_lineage_hash_structure(\%lineages, \@lineage);

		$species_counter++;
	    }
	}
	
	close INPUT || die "ERROR: could not close file '$input_fasta_file' after read";

	print STDOUT "$species_counter species for constraint tree\n";
	
	if (not $args{$TEST_OPTION})
	{
	    open(OUTPUT, ">", $output_tree_file) || die "ERROR: could not open file '$output_tree_file' for write";

	    print OUTPUT join(",", &lineage_hash_to_tree(\%lineages, "", $args{$INTERNAL_OPTION})) . ";\n";

	    close OUTPUT || die "ERROR: could not close file '$output_tree_file' after write";
	}

	$files_processed++;
	
	if ($args{$LIMIT_OPTION} && $files_processed == $args{$LIMIT_OPTION})
	{
	    last;
	}
    }

    print STDOUT "\n$files_processed files processed\n";
}

# add a lineage in list format to a hash structure representing a taxonomy
sub build_lineage_hash_structure
{
    # the first argument is a hash reference within the data structure
    
    # the second argument is a reference to list representing the lineage
    my $lineage_list = $_[1];

    my $taxon_name = shift @$lineage_list;

    # if there are no more names in the lineage, use a scalar value to save this as a leaf element
    if (not defined $taxon_name)
    {
	return $_[0] = 1;
    }
    # otherwise, create a key for the current hash reference and recurse on the remainder of the list
    else
    {
	&build_lineage_hash_structure($_[0]->{$taxon_name}, $lineage_list);
    }
}

# input a hash structure with lineage information from a taxonomy, and output a list in Newick tree format
sub lineage_hash_to_tree
{
    my ($lineages, $carried_name, $include_internal_names) = @_;
    
    my @subtree = ();
    
    foreach my $taxon_name (sort keys %$lineages)
    {
	# if the current node is a reference, it is internal, so recurse to its children, adding their subtrees
	if (ref($lineages->{$taxon_name}))
	{
	    my $node_name_to_add = "";

	    # only if internal node names are requested
	    if ($include_internal_names)
	    {
		# name carried over from a parent with only one child (which does not result in a node in the output tree)
		if ($carried_name)
		{
		    $node_name_to_add = $carried_name . $TAXONOMIC_LINEAGE_DELIMITER . $taxon_name;
		}
		else
		{
		    $node_name_to_add = $taxon_name;
		}
	    }
	    
	    # if this internal node has more than one child, create a new node in the output tree, and recurse
	    # to its children
	    if (scalar(keys %{$lineages->{$taxon_name}}) > 1)
	    {
		push(@subtree, "(" . join(",", &lineage_hash_to_tree($lineages->{$taxon_name}, "", $include_internal_names)) .
		     ")$node_name_to_add");
	    }
	    # if this is an internal node with only one child, it should not be a node in the output tree; instead
	    # add its name to the eventual internal node name of the first child which has more than one child
	    else
	    {
		push(@subtree, &lineage_hash_to_tree($lineages->{$taxon_name}, $node_name_to_add, $include_internal_names));
	    }
	}
	# otherwise, this is a leaf, so simply add its name
	else
	{
	    push(@subtree, $taxon_name);
	}
    }
    
    return @subtree;
}

sub help
{
    my $HELP = <<HELP;
Syntax: $0 -$INPUT_OPTION <dir> -$OUTPUT_OPTION <dir> -$TAXONOMY_OPTION <txt> [-$INTERNAL_OPTION] [-$EXTENSION_OPTION <ext>] [-$LIMIT_OPTION <int>] [-$TEST_OPTION] [-$FORCE_OPTION]

For each file in a directory of FASTA files, determine the species
present, retrieve their taxonomic lineages from '-$TAXONOMY_OPTION',
and create a constraint tree (for input to, e.g., RAxML) based on
their taxonomic relationships.

Taxon names must be delimited from sequence IDs by '$FASTA_HEADER_TAXON_SEQUENCE_ID_SEPARATOR'.

Format of '-$TAXONOMY_OPTION' file: tab-delimited, no header line, two
columns. First column is species name, second column is taxonomic
lineage (not including species name). Ranks in taxonomic lineage are
delimited by "$TAXONOMIC_LINEAGE_DELIMITER".

    -$HELP_OPTION : print this message
    -$INPUT_OPTION : input directory of FASTA files
    -$OUTPUT_OPTION : output directory of constraint trees (Newick format)
    -$TAXONOMY_OPTION : tab-delimited text file with taxonomy
    -$INTERNAL_OPTION : include internal node names (NOTE: this option will not work with
                RAxML, and is included instead for tree visualization)
    -$EXTENSION_OPTION : extension for input files (default $DEFAULT_INPUT_FASTA_EXTENSION)
    -$LIMIT_OPTION : only process this many FASTA files
    -$TEST_OPTION : do not launch commands or write files, only print what would have run
    -$FORCE_OPTION : run even if previous output files exist
   
HELP

    print STDERR $HELP;
}

&main();
