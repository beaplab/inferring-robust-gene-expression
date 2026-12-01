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
use Constants qw ($DIRECTORY_DELIMITER $TEMPORARY_DIRECTORY $TAXTASTIC_EXECUTABLE_PATH $RPPR_EXECUTABLE_PATH
                  $DEFAULT_INPUT_TREE_EXTENSION $OUTPUT_TREE_EXTENSION $TAXONOMIC_LINEAGE_DELIMITER
                  @TAXTASTIC_ARGUMENTS $TAXTASTIC_NODE_ID_COLUMN $TAXTASTIC_PARENT_ID_COLUMN $TAXTASTIC_RANK_NAME_COLUMN
                  $TAXTASTIC_TAXON_NAME_COLUMN $TAXTASTIC_RANK_NAME_PREFIX $TAXTASTIC_LOWEST_RANK_NAME $TAXTASTIC_ROOT_NODE_NAME
                  $TAXTASTIC_INPUT_FILE_DELIMITER $TAXTASTIC_SEQUENCE_NAME_COLUMN @RPPR_ARGUMENTS $RPPR_OUTPUT_TREE_EXTENSION
                  @RPPR_COLOR_CHANNELS_TO_SUBSTITUTE @RPPR_SUBSTITUTE_COLOR_PALETTE
                  $PHYLOXML_PHYLOGENY_TAG_NAME $PHYLOXML_CLADE_TAG_NAME $PHYLOXML_COLOR_TAG_NAME);

# names of command line options
my $HELP_OPTION = 'help';
my $INPUT_OPTION = 'input';
my $OUTPUT_OPTION = 'output';
my $TAXONOMY_OPTION = 'taxonomy';
my $SPECIESPREFIX_OPTION = 'speciesprefix';
my $PREFIX_OPTION = 'prefix';
my $EXTENSION_OPTION = 'extension';
my $LIMIT_OPTION = 'limit';
my $TEST_OPTION = 'test';
my $FORCE_OPTION = 'force';

# types for command line options; see 'Getopt::Long' Perl documentation for information on option types
my %OPTION_TYPES = ($HELP_OPTION => '',
		    $INPUT_OPTION => '=s',
		    $OUTPUT_OPTION => '=s',
		    $TAXONOMY_OPTION => '=s',
		    $SPECIESPREFIX_OPTION => '=s',
		    $PREFIX_OPTION => '=s',
		    $EXTENSION_OPTION => '=s',
		    $LIMIT_OPTION => '!',
		    $TEST_OPTION => '!',
		    $FORCE_OPTION => '!');

my $taxonomy_id_counter = 1;

sub main 
{
    my %args = &GetOptions::get_options(\%OPTION_TYPES);

    if ($args{$HELP_OPTION} || (not ($args{$INPUT_OPTION} && $args{$OUTPUT_OPTION} && $args{$TAXONOMY_OPTION})))
    {
	&help();
	exit;
    }

    my $extension_to_use = $args{$EXTENSION_OPTION} || $DEFAULT_INPUT_TREE_EXTENSION;

    if ($extension_to_use eq "none")
    {
	$extension_to_use = "";
    }

    my $prefix_to_use = $args{$PREFIX_OPTION} || "";
    
    # first create the overall taxonomy file that will be used with every gene
    open(TAXONOMY, $args{$TAXONOMY_OPTION}) || die "ERROR: could not open file '$args{$TAXONOMY_OPTION}' for read";

    # parent/child relationships for each node
    my %child_ids = ();

    # full taxonomic lineage information for each node
    my %full_taxonomy = ();

    # record numbered ranks used (between root and lowest rank)
    my %numbered_ranks = ();
    
    # add the required root node in the taxonomy
    $full_taxonomy{$taxonomy_id_counter}->{$TAXTASTIC_NODE_ID_COLUMN} = $taxonomy_id_counter;
    $full_taxonomy{$taxonomy_id_counter}->{$TAXTASTIC_PARENT_ID_COLUMN} = $taxonomy_id_counter;
    $full_taxonomy{$taxonomy_id_counter}->{$TAXTASTIC_RANK_NAME_COLUMN} = $TAXTASTIC_ROOT_NODE_NAME;
    $full_taxonomy{$taxonomy_id_counter}->{$TAXTASTIC_TAXON_NAME_COLUMN} = $TAXTASTIC_ROOT_NODE_NAME;
    $full_taxonomy{$taxonomy_id_counter}->{$TAXTASTIC_ROOT_NODE_NAME} = $taxonomy_id_counter;
    
    while (<TAXONOMY>)
    {
	chomp;
	
	my ($species_name, $lineage) = split("\t");

	my @lineage = split($TAXONOMIC_LINEAGE_DELIMITER, $lineage);

	push(@lineage, $species_name);
	
	&taxonomy_from_lineage(1, 1, \%child_ids, \%full_taxonomy, \%numbered_ranks, \@lineage);
    }
    
    close TAXONOMY || die "ERROR: could not close file '$args{$TAXONOMY_OPTION}' after read";

    # print the taxonomy, now that all possible ranks are known
    my $temporary_taxonomy_file = $TEMPORARY_DIRECTORY . $DIRECTORY_DELIMITER . "taxonomy.csv";

    # record the taxonomy ID for each species, to produce a file linking sequences in each gene tree to their taxonomy ID
    my %species_name_to_taxon_id = ();

    if (not $args{$TEST_OPTION})
    {
	open(TEMP_TAXONOMY, ">", $temporary_taxonomy_file) || die "ERROR: could not open file '$temporary_taxonomy_file' for write";
    
	my @numbered_rank_names = ();
	
	foreach my $numbered_rank_index (sort { $a <=> $b } keys %numbered_ranks)
	{
	    push(@numbered_rank_names, $TAXTASTIC_RANK_NAME_PREFIX . $numbered_rank_index);
	}
	
	my @columns_to_print = ($TAXTASTIC_PARENT_ID_COLUMN, $TAXTASTIC_RANK_NAME_COLUMN,
				$TAXTASTIC_TAXON_NAME_COLUMN, $TAXTASTIC_ROOT_NODE_NAME, @numbered_rank_names,
				$TAXTASTIC_LOWEST_RANK_NAME);
	
	print TEMP_TAXONOMY "\"" . $TAXTASTIC_NODE_ID_COLUMN . "\"";
	
	foreach my $column_to_print (@columns_to_print)
	{
	    print TEMP_TAXONOMY $TAXTASTIC_INPUT_FILE_DELIMITER . "\"" . $column_to_print . "\"";
	}
	
	print TEMP_TAXONOMY "\n";
	
	# print nodes in sorted order, for ease of reading
	foreach my $node_id (sort { $a <=> $b } keys %full_taxonomy)
	{
	    print TEMP_TAXONOMY "\"" . $node_id . "\"";
	    
	    foreach my $column_to_print (@columns_to_print)
	    {
		print TEMP_TAXONOMY $TAXTASTIC_INPUT_FILE_DELIMITER . "\"" .
		    ($full_taxonomy{$node_id}->{$column_to_print} || "") . "\"";
	    }
	    
	    print TEMP_TAXONOMY "\n";
	    
	    if ($full_taxonomy{$node_id}->{$TAXTASTIC_RANK_NAME_COLUMN} eq $TAXTASTIC_LOWEST_RANK_NAME)
	    {
		$species_name_to_taxon_id{$full_taxonomy{$node_id}->{$TAXTASTIC_TAXON_NAME_COLUMN}} = $node_id;
	    }
	}
	
	close TEMP_TAXONOMY || die "ERROR: could not close file '$temporary_taxonomy_file' after write";
    }
    # if the test option is specified, instead of writing files only record the taxonomy ID for each species
    else
    {
	foreach my $node_id (keys %full_taxonomy)
	{
	    if ($full_taxonomy{$node_id}->{$TAXTASTIC_RANK_NAME_COLUMN} eq $TAXTASTIC_LOWEST_RANK_NAME)
	    {
		$species_name_to_taxon_id{$full_taxonomy{$node_id}->{$TAXTASTIC_TAXON_NAME_COLUMN}} = $node_id;
	    }
	}
    }

    opendir(INPUT_DIR, $args{$INPUT_OPTION}) || die "ERROR: could not open directory '$args{$INPUT_OPTION}' for read";

    my @directories = readdir(INPUT_DIR);
    
    closedir INPUT_DIR || die "ERROR: could not close directory '$args{$INPUT_OPTION}' after read";

    my $tree_counter = 0;
    
    # process directories in sorted order (case insensitive), to make it easy to follow progress
    foreach my $directory (sort { lc($a) cmp lc($b) } @directories)
    {
	if ($directory eq "." || $directory eq "..")
	{
	    next;
	}

	my $gene_name = $directory;
	
	print STDOUT "--- $gene_name ---\n";
	
	my $input_tree_file = $args{$INPUT_OPTION} . $DIRECTORY_DELIMITER . $directory . $DIRECTORY_DELIMITER .
	    $prefix_to_use . $gene_name . $extension_to_use;

	if (not -e $input_tree_file)
	{
	    die "ERROR: expected tree file '$input_tree_file' does not exist";
	}
	
	my $temporary_reference_package_directory = $TEMPORARY_DIRECTORY . $DIRECTORY_DELIMITER . $gene_name;
	
	my $output_tree_file = $args{$OUTPUT_OPTION} . $DIRECTORY_DELIMITER . $gene_name . $OUTPUT_TREE_EXTENSION;
	
	if (-e $output_tree_file && (not -z $output_tree_file) && (not $args{$FORCE_OPTION}))
	{
	    print STDOUT "Skipping '$gene_name', output file '$output_tree_file' already exists\n";
	    
	    next;
	}
	
	# build a reference package with the taxonomy and this gene tree
	if ((not -e $temporary_reference_package_directory) || $args{$FORCE_OPTION})
	{
	    # create a file linking each sequence in the gene tree to its taxonomy ID
	    my $temporary_seq_info_file = $TEMPORARY_DIRECTORY . $DIRECTORY_DELIMITER . $gene_name . ".seq_info.csv";
	    
	    if (not $args{$TEST_OPTION})
	    {
		open(SEQ_INFO, ">", $temporary_seq_info_file) || die "ERROR: could not open file " .
		    "'$temporary_seq_info_file' for write";
		
		print SEQ_INFO join($TAXTASTIC_INPUT_FILE_DELIMITER,
				    ("\"" . $TAXTASTIC_SEQUENCE_NAME_COLUMN . "\"",
				     "\"" . $TAXTASTIC_NODE_ID_COLUMN . "\"")) . "\n";
	    }
	    
	    open(INPUT_TREE, $input_tree_file) || die "ERROR: could not open file '$input_tree_file' for read";
	    
	    while (<INPUT_TREE>)
	    {
		chomp;
		
		foreach my $parenthesis_token (split(/\(/))
		{
		    foreach my $comma_token (split(/,/, $parenthesis_token))
		    {
			my ($sequence_name, undef) = split(/[:)]/, $comma_token);
			my ($species_name, undef) = split(/@/, $sequence_name);

			if ($args{$SPECIESPREFIX_OPTION})
			{
			    my (undef, @name_tokens) = split($args{$SPECIESPREFIX_OPTION}, $species_name);

			    $species_name = join($args{$SPECIESPREFIX_OPTION}, @name_tokens);
			}
			
			my $taxon_id = $species_name_to_taxon_id{$species_name};
			
			if (not defined $taxon_id)
			{
			    die "ERROR: in gene tree '$input_tree_file', could not match sequence '$sequence_name' with " .
				"taxon name '$species_name' to a taxon identifier from '$args{$TAXONOMY_OPTION}'";
			}
			
			if (not $args{$TEST_OPTION})
			{
			    print SEQ_INFO join($TAXTASTIC_INPUT_FILE_DELIMITER, ($sequence_name, $taxon_id)) . "\n";
			}
		    }
		}
	    }
	    
	    if (not $args{$TEST_OPTION})
	    {
		close SEQ_INFO || die "ERROR: could not close file '$temporary_seq_info_file' after write";
	    }
	    
	    close INPUT_TREE || die "ERROR: could not close file '$input_tree_file' after read";
	    
	    # run taxtastic to create the reference package
	    my @taxtastic_command = ($TAXTASTIC_EXECUTABLE_PATH,
				     @TAXTASTIC_ARGUMENTS,
				     "--package-name", $temporary_reference_package_directory,
				     "--locus", $gene_name,
				     "--seq-info", $temporary_seq_info_file,
				     "--tree-file", $input_tree_file,
				     "--taxonomy", $temporary_taxonomy_file,
				     "--rppr", $RPPR_EXECUTABLE_PATH);
	    
	    if (-e $temporary_reference_package_directory && $args{$FORCE_OPTION})
	    {
		push(@taxtastic_command, "--clobber");
	    }
	    
	    my $taxtastic_command = join(" ", @taxtastic_command);
	    
	    print STDOUT "$taxtastic_command\n";
	    
	    if (not $args{$TEST_OPTION})
	    {
		&IPC::Run::run(\@taxtastic_command) || die "ERROR: could not run '$taxtastic_command': $?";
	    }
	}
	
	# run rppr to identify discordances between the gene tree and the taxonomy
	my $temporary_discordance_tree_file = $TEMPORARY_DIRECTORY . $DIRECTORY_DELIMITER . $gene_name . ".discordances" .
	    $OUTPUT_TREE_EXTENSION;
	
	my @rppr_command = ($RPPR_EXECUTABLE_PATH,
			    @RPPR_ARGUMENTS,
			    "-c", $temporary_reference_package_directory,
			    "-t", $temporary_discordance_tree_file);
	
	my $rppr_command = join(" ", @rppr_command);
	
	print STDOUT "$rppr_command\n";
	
	$tree_counter++;
	
	if (not $args{$TEST_OPTION})
	{
	    &IPC::Run::run(\@rppr_command) || die "ERROR: could not run '$rppr_command': $?";
	}
	else
	{
	    if ($args{$LIMIT_OPTION} && $tree_counter == $args{$LIMIT_OPTION})
	    {
		last;
	    }
	    else
	    {
		next;
	    }
	}
	
	# parse the separate trees generated at each taxonomic rank to create a single output tree, with discordances
	# colored by their taxonomic rank, using the 8-class YlOrRd palette from ColorBrewer v2.0 (http://colorbrewer2.org)
	open(DISCORDANCE_INPUT, $temporary_discordance_tree_file) || die "ERROR: could not open file " .
	    "'$temporary_discordance_tree_file' for read";
	open(DISCORDANCE_OUTPUT, ">", $output_tree_file) || die "ERROR: could not open file '$output_tree_file' for write";
	
	my $xml_header = <DISCORDANCE_INPUT>;
	
	print DISCORDANCE_OUTPUT $xml_header;
	
	my $tree_line = <DISCORDANCE_INPUT>;
	
	my @phylogenies = split(/$PHYLOXML_PHYLOGENY_TAG_NAME/o, $tree_line);
	
	my $tree_header = shift @phylogenies;
	my $tree_footer = pop @phylogenies;
	
	my @output_clades = ();
	
	for (my $index = 0; $index < scalar(@phylogenies); $index += 2)
	{
	    my @clades = split(/<$PHYLOXML_CLADE_TAG_NAME>/o, $phylogenies[$index]);
	    
	    for (my $clade = 0; $clade < scalar(@clades); $clade++)
	    {
		if ($clades[$clade] =~ /<$PHYLOXML_COLOR_TAG_NAME>/o)
		{
		    if ((not defined $output_clades[$clade]) || $output_clades[$clade] !~ /<$PHYLOXML_COLOR_TAG_NAME>/o)
		    {
			$output_clades[$clade] = $clades[$clade];
			
			for (my $substitute_index = 0; $substitute_index < scalar(@RPPR_COLOR_CHANNELS_TO_SUBSTITUTE);
			     $substitute_index++)
			{
			    my $target_color = $RPPR_COLOR_CHANNELS_TO_SUBSTITUTE[$substitute_index];
			    
			    # rescale the total number of ranks to the size of the palette
			    my $rescaled_color_index =
				int((scalar(@RPPR_SUBSTITUTE_COLOR_PALETTE) / scalar(@phylogenies)) * $index);
			    
			    my $substitute_color = $RPPR_SUBSTITUTE_COLOR_PALETTE[$rescaled_color_index]->[$substitute_index];
			    
			    $output_clades[$clade] =~ s/<$target_color>\d+/<$target_color>$substitute_color/;
			}
		    }
		}
		elsif (not defined $output_clades[$clade])
		{
		    $output_clades[$clade] = $clades[$clade];
		}
	    }
	}
	
	print DISCORDANCE_OUTPUT join($PHYLOXML_PHYLOGENY_TAG_NAME, ($tree_header,
								     join("<$PHYLOXML_CLADE_TAG_NAME>", @output_clades),
								     $tree_footer)) . "\n";
	
	close DISCORDANCE_INPUT || die "ERROR: could not close file '$temporary_discordance_tree_file' after read";
	close DISCORDANCE_OUTPUT || die "ERROR: could not close file '$output_tree_file' after write";
	
	if ($args{$LIMIT_OPTION} && $tree_counter == $args{$LIMIT_OPTION})
	{
	    last;
	}
    }
}

sub taxonomy_from_lineage
{
    my ($rank_number, $parent_id, $child_ids, $full_taxonomy, $numbered_ranks, $lineage) = @_;

    my $remaining_in_lineage = scalar(@$lineage);
    my $taxon_name = shift @$lineage;

    my $rank_name = $TAXTASTIC_RANK_NAME_PREFIX . $rank_number;

    if ($remaining_in_lineage == 1)
    {
	$rank_name = $TAXTASTIC_LOWEST_RANK_NAME;
    }
    else
    {
	$numbered_ranks->{$rank_number} = 1;
    }
    
    # only define a new node if this parent/child relationship has not yet been recorded
    if (not defined $child_ids->{$parent_id}->{$taxon_name})
    {
	# increment the counter, which will be the new ID for this node
	$taxonomy_id_counter++;

	# record this node as a child of its parent
	$child_ids->{$parent_id}->{$taxon_name} = $taxonomy_id_counter;

	# add this node to the full taxonomy 
	$full_taxonomy->{$taxonomy_id_counter}->{$TAXTASTIC_NODE_ID_COLUMN} = $taxonomy_id_counter;
	$full_taxonomy->{$taxonomy_id_counter}->{$TAXTASTIC_PARENT_ID_COLUMN} = $parent_id;
	$full_taxonomy->{$taxonomy_id_counter}->{$TAXTASTIC_RANK_NAME_COLUMN} = $rank_name;
	$full_taxonomy->{$taxonomy_id_counter}->{$TAXTASTIC_TAXON_NAME_COLUMN} = $taxon_name;
	$full_taxonomy->{$taxonomy_id_counter}->{$TAXTASTIC_ROOT_NODE_NAME} = 1;
	$full_taxonomy->{$taxonomy_id_counter}->{$rank_name} = $taxonomy_id_counter;
	
	# retrieve higher taxonomic node IDs, for ranks up to 1, from the parent node
	for (my $higher_rank_number = $rank_number - 1; $higher_rank_number > 0; $higher_rank_number--)
	{
	    my $higher_rank_name = $TAXTASTIC_RANK_NAME_PREFIX . $higher_rank_number;
	    
	    $full_taxonomy->{$taxonomy_id_counter}->{$higher_rank_name} = $full_taxonomy->{$parent_id}->{$higher_rank_name};
	}
    }

    # the ID for this node, which will become the parent ID for its children
    my $node_id = $child_ids->{$parent_id}->{$taxon_name};

    if ($remaining_in_lineage > 1)
    {
	&taxonomy_from_lineage($rank_number + 1, $node_id, $child_ids, $full_taxonomy, $numbered_ranks, $lineage);
    }
}

sub help
{
    my $HELP = <<HELP;
Syntax: $0 -$INPUT_OPTION <dir> -$OUTPUT_OPTION <dir> -$TAXONOMY_OPTION <txt> [-$SPECIESPREFIX_OPTION <delimiter>] [-$PREFIX_OPTION <prefix>] [-$EXTENSION_OPTION <ext>] [-$LIMIT_OPTION <int>] [-$TEST_OPTION] [-$FORCE_OPTION]

Compare gene trees to a taxonomy using taxtastic @TAXTASTIC_ARGUMENTS
and rppr @RPPR_ARGUMENTS. Produce a single output tree, where
discordances are represented by branches colored by the taxonomic rank
of the discordance.

taxtastic executable path: $TAXTASTIC_EXECUTABLE_PATH
rppr executable path: $RPPR_EXECUTABLE_PATH

Extension for output files: $OUTPUT_TREE_EXTENSION

Writes intermediate input/output files to: $TEMPORARY_DIRECTORY

Input tree in Newick format, output tree in PhyloXML format.

Format of '-$TAXONOMY_OPTION' file: tab-delimited, no header line, two
columns. First column is species name, second column is taxonomic
lineage (not including species name). Ranks in taxonomic lineage are
delimited by "$TAXONOMIC_LINEAGE_DELIMITER".

    -$HELP_OPTION : print this message
    -$INPUT_OPTION : input directory of subdirectories containing gene trees
    -$OUTPUT_OPTION : output directory of gene trees compared to taxonomy
    -$TAXONOMY_OPTION : tab-delimited text file with taxonomy
    -$SPECIESPREFIX_OPTION : species names in the input tree have a prefix (e.g., "ADDED_");
                     when matching species names to the taxonomy, remove text up to the
                     first specified delimiter (e.g., "_")
    -$PREFIX_OPTION : input trees start with this prefix (e.g., "RAxML_bipartitions.")
    -$EXTENSION_OPTION : extension for input files (default $DEFAULT_INPUT_TREE_EXTENSION); "none" any/no extension
    -$LIMIT_OPTION : only compare this many gene trees
    -$TEST_OPTION : do not launch commands or write files, only print what would have run
    -$FORCE_OPTION : run even if previous output files exist
   
HELP

    print STDERR $HELP;
}

&main();
