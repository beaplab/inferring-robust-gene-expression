#!/usr/bin/env perl

use warnings;
use strict;

use IPC::Run;

# in order to search for modules in the directory where this script is located
use File::Basename;
use Cwd;
use lib dirname (&Cwd::abs_path(__FILE__));

# modules in this distribution
use GetOptions;
use Table;
use Constants qw ($DIRECTORY_DELIMITER $TEMPORARY_DIRECTORY $BLAT_EXECUTABLE_PATH $FSA_EXECUTABLE_PATH
                  $BLAT_SOURCE_INPUT_FASTA_EXTENSION $BLAT_TARGET_INPUT_FASTA_EXTENSION @BLAT_ARGUMENTS
                  $BLAT_OUTPUT_EXTENSION $BLAT_OUTPUT_HEADER_ROWS $BLAT_OUTPUT_TARGET_SEQUENCE_COLUMN
                  $BLAT_OUTPUT_TABLE_DELIMITER $BLAT_OUTPUT_BLOCK_DELIMITER $BLAT_MAXIMUM_HITS
                  $BLAT_OUTPUT_FASTA_RECORD_IDENTIFIER
                  @FSA_ARGUMENTS $FSA_OUTPUT_GAP_CHARACTER $OUTPUT_FASTA_EXTENSION 
                  $FASTA_HEADER_TAXON_SEQUENCE_ID_SEPARATOR
                  $BLAT_TARGET_SPECIES_COLUMN $BLAT_SOURCE_SPECIES_COLUMN
                  $BLAT_SOURCE_SPECIES_DELIMITER);

# names of command line options
my $HELP_OPTION = 'help';
my $SOURCE_OPTION = 'source';
my $TARGET_OPTION = 'target';
my $OUTPUT_OPTION = 'output';
my $INFO_OPTION = 'info';
my $SUMMARY_OPTION = 'summary';
my $LIMIT_OPTION = 'limit';
my $TEST_OPTION = 'test';
my $FORCE_OPTION = 'force';

# types for command line options; see 'Getopt::Long' Perl documentation for information on option types
my %OPTION_TYPES = ($HELP_OPTION => '',
		    $SOURCE_OPTION => '=s',
		    $TARGET_OPTION => '=s',
		    $OUTPUT_OPTION => '=s',
		    $INFO_OPTION => '=s',
		    $SUMMARY_OPTION => '=s',
		    $LIMIT_OPTION => '!',
		    $TEST_OPTION => '!',
		    $FORCE_OPTION => '!');

sub main 
{
    my %args = &GetOptions::get_options(\%OPTION_TYPES);

    if ($args{$HELP_OPTION} || (not ($args{$SOURCE_OPTION} && $args{$TARGET_OPTION} && $args{$OUTPUT_OPTION} &&
				     $args{$INFO_OPTION})))
    {
	&help();
	exit;
    }

    # read in which source species should be used as queries for each target species
    open(INFO, $args{$INFO_OPTION}) || die "ERROR: could not open file '$args{$INFO_OPTION}' for read";

    my $info_header = <INFO>;

    my %input_column_headers = &Table::get_column_header_indices([$BLAT_TARGET_SPECIES_COLUMN, $BLAT_SOURCE_SPECIES_COLUMN],
								 $info_header);

    my $row_count = 1;

    my %source_species = ();

    while (<INFO>)
    {
	chomp;

	$row_count++;

	my @columns = split("\t");

	my ($target_species, $source_species) =
	    ($columns[$input_column_headers{$BLAT_TARGET_SPECIES_COLUMN}],
	     $columns[$input_column_headers{$BLAT_SOURCE_SPECIES_COLUMN}]);

	if (not (defined $target_species && defined $source_species))
	{
	    die "ERROR: row $row_count missing target species or source species";
	}

	$source_species{$target_species} = $source_species;
    }

    close INFO || die "ERROR: could not close file '$args{$INFO_OPTION}' after read";

    # gather the list of target FASTA files and their species names
    my %target_fasta_files = ();

    if (-d $args{$TARGET_OPTION})
    {
	opendir(TARGET_DIR, $args{$TARGET_OPTION}) || die "ERROR: could not open directory '$args{$TARGET_OPTION}' for read";
	
	foreach my $file_name (readdir(TARGET_DIR))
	{
	    if ($file_name =~ /\Q$BLAT_TARGET_INPUT_FASTA_EXTENSION\E$/o)
	    {
		my @file_name_tokens = split(/\./, $file_name);
		
		my $target_species_name = shift @file_name_tokens;

		if (not defined $source_species{$target_species_name})
		{
		    die "ERROR: source species information not present in '-$INFO_OPTION' for target species " .
			"'$target_species_name'";
		}
		    
		$target_fasta_files{$target_species_name} = $args{$TARGET_OPTION} . $DIRECTORY_DELIMITER . $file_name;
	    }
	}
	
	closedir TARGET_DIR || die "ERROR: could not close directory '$args{$TARGET_OPTION}' after read";
    }
    else
    {
	my @directory_tokens = split($DIRECTORY_DELIMITER, $args{$TARGET_OPTION});
	
	my $file_name = pop @directory_tokens;
	
	my @file_name_tokens = split(/\./, $file_name);
	
	my $target_species_name = shift @file_name_tokens;
	
	if (not defined $source_species{$target_species_name})
	{
	    die "ERROR: source species information not present in '-$INFO_OPTION' for target species '$target_species_name'";
	}
	
	$target_fasta_files{$target_species_name} = $args{$TARGET_OPTION};
    }

    # gather the list of source FASTA files (one per gene)
    opendir(SOURCE_DIR, $args{$SOURCE_OPTION}) || die "ERROR: could not open directory '$args{$SOURCE_OPTION}' for read";

    my %source_fasta_files = ();
    
    foreach my $file_name (readdir(SOURCE_DIR))
    {
	if ($file_name =~ /(.*?)\Q$BLAT_SOURCE_INPUT_FASTA_EXTENSION\E$/o)
	{
	    my $gene_name = $1;

	    my $source_fasta_file = $args{$SOURCE_OPTION} . $DIRECTORY_DELIMITER . $file_name;

	    $source_fasta_files{$gene_name} = $source_fasta_file;
	}
    }

    closedir SOURCE_DIR || die "ERROR: could not close directory '$args{$SOURCE_OPTION}' after read";
    
    if ($args{$SUMMARY_OPTION} && (not $args{$TEST_OPTION}))
    {
	if ((not -e $args{$SUMMARY_OPTION}) || (-e $args{$SUMMARY_OPTION} && $args{$FORCE_OPTION}))
	{
	    open(SUMMARY, ">", $args{$SUMMARY_OPTION}) || die "ERROR: could not open file '$args{$SUMMARY_OPTION}' for write";
	    
	    print SUMMARY join("\t", ("Target_Species", "Query_Species", "Gene_Name", "Query_Sequences", "BLAT_Hits",
				      "Consensus_Seq_Length", "Proportion_Majority_Characters")) . "\n";
	}
	else
	{
	    open(SUMMARY, ">>", $args{$SUMMARY_OPTION}) || die "ERROR: could not open file '$args{$SUMMARY_OPTION}' for append";
	}
    }

    print STDOUT "Searching " . scalar(keys %target_fasta_files) . " species\n";

    # multiple target species may share the same source species, so cache the sequences/files in order to avoid
    # having to re-read or re-write
    my %query_sequences = ();
    my %query_fasta_files = ();
    
    # counter for the number of species searched
    my $species_counter = 0;
    
    # process one target species at a time (in sorted order, case insensitive, for convenience)
    foreach my $target_species_name (sort { lc($a) cmp lc($b) } keys %target_fasta_files)
    {
	my $source_species_names = $source_species{$target_species_name};

	print STDOUT "--- $target_species_name (source species: $source_species_names) ---\n";

	my $target_species_output_file = $args{$OUTPUT_OPTION} . $DIRECTORY_DELIMITER . $target_species_name .
	    $OUTPUT_FASTA_EXTENSION;

	if (-e $target_species_output_file)
	{
	    if (not $args{$FORCE_OPTION})
	    {
		print STDOUT "Output file '$target_species_output_file' exists, skipping all subsequent steps.\n";

		next;
	    }
	}
	
	if (not $args{$TEST_OPTION})
	{
	    open(OUTPUT, ">", $target_species_output_file) || die "ERROR: could not open file " .
		"'$target_species_output_file' for write";
	}

	# make a hash of source species for this target species, whose sequences will be collected for each gene
	my %source_species_to_collect = ();
	my @species_names_for_query_file_name = ();
	
	foreach my $source_species_name (split($BLAT_SOURCE_SPECIES_DELIMITER, $source_species_names))
	{
	    $source_species_to_collect{$source_species_name} = 1;

	    my $clean_source_species_name = $source_species_name;

	    $clean_source_species_name =~ s/[^A-Za-z0-9_]//g;

	    push(@species_names_for_query_file_name, $clean_source_species_name);
	}

	# used to give a unique numeric ID to each output record for the target species
	my $output_counter = 1;
	
	# search for each gene in the target species with BLAT, align with FSA and output a consensus sequence
	# (in sorted order, case insensitive, for convenience)
	foreach my $gene_name (sort { lc($a) cmp lc($b) } keys %source_fasta_files)
	{
	    print STDOUT "Query gene: $gene_name\n";

	    # check if this combination of gene name / source species is already cached; if not, read the appropriate species from
	    # the source FASTA file and write them to the query file
	    if (not defined $query_fasta_files{$gene_name}->{$source_species_names})
	    {
		my $query_fasta_file = $TEMPORARY_DIRECTORY. $DIRECTORY_DELIMITER .
		    join("_", ($gene_name, @species_names_for_query_file_name)) . $OUTPUT_FASTA_EXTENSION;

		# record the file path for future use
		$query_fasta_files{$gene_name}->{$source_species_names} = $query_fasta_file;

		if (not $args{$TEST_OPTION})
		{
		    open(ALL_SOURCE_SEQUENCES, $source_fasta_files{$gene_name}) || die "ERROR: could not open file " .
			"'$source_fasta_files{$gene_name}' for read";
		    
		    open(QUERY_SEQUENCES, ">", $query_fasta_file) || die "ERROR: could not open file " .
			"'$query_fasta_file' for write";
		    
		    my $current_species_name = "";
		    
		    while (<ALL_SOURCE_SEQUENCES>)
		    {
			if (/^>(.*)/)
			{
			    ($current_species_name, undef) = split($FASTA_HEADER_TAXON_SEQUENCE_ID_SEPARATOR, $1);
			    
			    if (defined $source_species_to_collect{$current_species_name})
			    {
				# if there is more than one sequence from the same species, only the last one in the
				# FASTA file will be used
				$query_sequences{$gene_name}->{$current_species_name} = "";
				
				print QUERY_SEQUENCES $_;
			    }
			}
			elsif (defined $source_species_to_collect{$current_species_name})
			{
			    $query_sequences{$gene_name}->{$current_species_name} .= $_;

			    # substitute lower case (segmasked positions) for X in BLAT input, because BLAT does
			    # not appear to use query masking information for translated searches
			    s/[a-z]/X/g;
			    
			    print QUERY_SEQUENCES $_;
			}
		    }
		    
		    close ALL_SOURCE_SEQUENCES || die "ERROR: could not close file '$source_fasta_files{$gene_name}' after read";
		    close QUERY_SEQUENCES || die "ERROR: could not close file '$query_fasta_file' after write";
		}
	    }

	    # if there are no query sequences for this gene, skip it
	    if (-z $query_fasta_files{$gene_name}->{$source_species_names} && (not $args{$TEST_OPTION}))
	    {
		print STDOUT "No query sequences, skipping BLAT and subsequent steps.\n";
		
		print SUMMARY join("\t", ($target_species_name, $source_species_names, $gene_name,
					  0, -1, -1, -1)) . "\n";
		next;
	    }
	    
	    # run BLAT
	    my $blat_output_file = $TEMPORARY_DIRECTORY . $DIRECTORY_DELIMITER .
		join("_", ($target_species_name, $gene_name)) . $BLAT_OUTPUT_EXTENSION;

	    my @blat_command = ($BLAT_EXECUTABLE_PATH, $target_fasta_files{$target_species_name},
				$query_fasta_files{$gene_name}->{$source_species_names}, @BLAT_ARGUMENTS, $blat_output_file);
	    my $blat_command = join(" ", @blat_command);
	    
	    if (not $args{$TEST_OPTION})
	    {
		&IPC::Run::run(\@blat_command) || die "ERROR: could not run '$blat_command': $?";
	    }
	    else
	    {
		print STDOUT $blat_command . "\n";
	    }

	    # collect and print individual target sequences (which could be from different target records, or from different
	    # locations in the same record) from BLAT output
	    my $fsa_input_file = $TEMPORARY_DIRECTORY . $DIRECTORY_DELIMITER .
		join("_", ($target_species_name, $gene_name)) . ".fsa_input" . $OUTPUT_FASTA_EXTENSION;
	    
	    # FSA requires input FASTA records to have unique names, so give them arbitrary names using a counter
	    my $target_sequence_counter = 0;
		
	    if (not $args{$TEST_OPTION})
	    {
		open(BLAT_OUTPUT, $blat_output_file) || die "ERROR: could not open file '$blat_output_file' for read";
		open(FSA_INPUT, ">", $fsa_input_file) || die "ERROR: could not open file '$fsa_input_file' for write";
		
		for (my $row_number = 0; $row_number < $BLAT_OUTPUT_HEADER_ROWS; $row_number++)
		{
		    my $header_row = <BLAT_OUTPUT>;
		}
		
		while (<BLAT_OUTPUT>)
		{
		    chomp;
		    
		    my @row_values = split($BLAT_OUTPUT_TABLE_DELIMITER);

		    my $target_sequence = $row_values[$BLAT_OUTPUT_TARGET_SEQUENCE_COLUMN];

		    # in BLAT output, different alignment blocks are listed in order, separated by a delimiter; since
		    # FSA will be aligning them afterwards, we simply remove the delimiter
		    $target_sequence =~ s/$BLAT_OUTPUT_BLOCK_DELIMITER//og;
		    
		    print FSA_INPUT ">TARGET_" . $target_sequence_counter . "\n";
		    print FSA_INPUT $target_sequence . "\n";
		    
		    $target_sequence_counter++;
		}
		
		close BLAT_OUTPUT || die "ERROR: could not close file '$blat_output_file' after read";
		
		# do not continue if there were no BLAT hits
		if (not $target_sequence_counter)
		{
		    print STDOUT "No BLAT hits, skipping alignment and consensus.\n";
		    
		    print SUMMARY join("\t", ($target_species_name, $source_species_names, $gene_name,
					      scalar(keys %{$query_sequences{$gene_name}}),
					      0, -1, -1)) . "\n";
		    
		    close FSA_INPUT || die "ERROR: could not close file '$fsa_input_file' after write";

		    next;
		}

		# do not continue if there were too many BLAT hits
		if ($target_sequence_counter > $BLAT_MAXIMUM_HITS)
		{
		    print STDOUT "Number of BLAT hits ($target_sequence_counter) exceeds the limit ($BLAT_MAXIMUM_HITS), " .
			"skipping alignment and consensus.\n";
		    
		    print SUMMARY join("\t", ($target_species_name, $source_species_names, $gene_name,
					      scalar(keys %{$query_sequences{$gene_name}}),
					      $target_sequence_counter, -1, -1)) . "\n";
		    
		    close FSA_INPUT || die "ERROR: could not close file '$fsa_input_file' after write";

		    next;
		}
		
		# add in full length query sequences, to serve as a "scaffold" for the alignment (they will not be used to
		# build the consensus sequence later)
		foreach my $query_species_name (keys %{$query_sequences{$gene_name}})
		{
		    # use the sequence counter to ensure the record name is unique, in case the input file contains more than
		    # 1 sequence from the same species
		    print FSA_INPUT ">QUERY_" . $query_species_name . "\n";
		    print FSA_INPUT $query_sequences{$gene_name}->{$query_species_name} . "\n";
		}
		
		close FSA_INPUT || die "ERROR: could not close file '$fsa_input_file' after write";
	    }
	    
	    # run FSA to align target and query sequences together
	    my $fsa_output_file = $TEMPORARY_DIRECTORY . $DIRECTORY_DELIMITER .
		join("_", ($target_species_name, $gene_name)) . ".fsa_output" . $OUTPUT_FASTA_EXTENSION;
	    
	    my @fsa_command = ($FSA_EXECUTABLE_PATH, @FSA_ARGUMENTS, $fsa_input_file);
	    my @fsa_command_redirect = (">", $fsa_output_file);
	    my $fsa_command = join(" ", @fsa_command, @fsa_command_redirect);
	    
	    if (not $args{$TEST_OPTION})
	    {
		&IPC::Run::run(\@fsa_command, @fsa_command_redirect) || die "ERROR: could not run '$fsa_command': $?";

		# record the count of non-gap characters in target sequences at each position
		open(FSA_OUTPUT, $fsa_output_file) || die "ERROR: could not open file '$fsa_output_file' for read";

		my @target_sequences = ();
		my $reading_target_sequence = 0;
		my $target_sequence_index = 0;
		
		while (<FSA_OUTPUT>)
		{
		    if (/^>/)
		    {
			if (/^>TARGET_/)
			{
			    $reading_target_sequence = 1;
			    $target_sequence_index = 0;
			}
			else
			{
			    $reading_target_sequence = 0;
			}
		    }
		    elsif ($reading_target_sequence)
		    {
			chomp;
			
			foreach my $character (split(""))
			{
			    if ($character ne $FSA_OUTPUT_GAP_CHARACTER)
			    {
				if (not defined $target_sequences[$target_sequence_index]->{$character})
				{
				    $target_sequences[$target_sequence_index]->{$character} = 1;
				}
				else
				{
				    $target_sequences[$target_sequence_index]->{$character}++;
				}
			    }

			    $target_sequence_index++;
			}
		    }
		}
		 
		close FSA_OUTPUT || die "ERROR: could not close file '$fsa_output_file' after read";
		
		# create and print a consensus sequence from the target sequences in the alignment, using the >50% rule
		my $consensus_sequence = "";
		my $positions_with_sequence = 0;
		
		foreach my $character_counts (@target_sequences)
		{
		    my @sorted_characters = sort { $character_counts->{$a} <=> $character_counts->{$b} } keys %$character_counts;

		    # skip positions in the alignment that are gaps for all target sequences
		    if (not scalar(@sorted_characters))
		    {
			next;
		    }

		    $positions_with_sequence++;
		    
		    my $most_frequent_character = pop @sorted_characters;

		    if ($character_counts->{$most_frequent_character} > scalar(@sorted_characters) / 2)
		    {
			$consensus_sequence .= $most_frequent_character;
		    }
		}

		print OUTPUT ">" . sprintf("%04d", $output_counter) . $BLAT_OUTPUT_FASTA_RECORD_IDENTIFIER . $gene_name . "\n";
		print OUTPUT $consensus_sequence . "\n";

		$output_counter++;
		
		print SUMMARY join("\t", ($target_species_name, $source_species_names, $gene_name,
					  scalar(keys %{$query_sequences{$gene_name}}),
					  $target_sequence_counter, length($consensus_sequence),
					  length($consensus_sequence) / $positions_with_sequence)) . "\n";
	    }
	    else
	    {
		print STDOUT $fsa_command . "\n";
	    }
	}

	if (not $args{$TEST_OPTION})
	{
	    close OUTPUT || die "ERROR: could not close file '$target_species_output_file' for write";
	}

	$species_counter++;
	
	if ($args{$LIMIT_OPTION} && $species_counter == $args{$LIMIT_OPTION})
	{
	    last;
	}
    }

    if ($args{$SUMMARY_OPTION} && (not $args{$TEST_OPTION}))
    {
	close SUMMARY || die "ERROR: could not close file '$args{$SUMMARY_OPTION}' after write or append";
    }
}

sub help
{
    my $HELP = <<HELP;
Syntax: $0 -$SOURCE_OPTION <dir> -$TARGET_OPTION <file or dir> -$OUTPUT_OPTION <dir> -$INFO_OPTION <txt> [-$SUMMARY_OPTION <txt>] [-$LIMIT_OPTION <int>] [-$TEST_OPTION] [-$FORCE_OPTION]

Search the genome sequence FASTA files in '-$TARGET_OPTION' with the
set of protein sequences for genes in '-$SOURCE_OPTION'. Protein
sequences should be soft masked with segmasker (using
mask_sequences_with_SEG.pl).

For each gene, select the sequences for the species listed in
'-$BLAT_SOURCE_SPECIES_COLUMN' of the spreadsheet specified in
'-$INFO_OPTION', and use them as queries with BLAT. Retrieve all
hits, align them using the queries as a scaffold, and then derive a
consensus sequence for the target based on majority rule.

Source species are delimited by '$BLAT_SOURCE_SPECIES_DELIMITER'.

Prints the sequences of selected hits to '-$OUTPUT_OPTION', with one
output file per species.

Columns expected in '-$INFO_OPTION':
$BLAT_TARGET_SPECIES_COLUMN, $BLAT_SOURCE_SPECIES_COLUMN

BLAT executable: $BLAT_EXECUTABLE_PATH
FSA executable: $FSA_EXECUTABLE_PATH
FSA arguments: @FSA_ARGUMENTS

Maximum number of allowed BLAT hits per target species per gene: $BLAT_MAXIMUM_HITS

    -$HELP_OPTION : print this message
    -$SOURCE_OPTION : directory containing sequences of source/query genes
    -$TARGET_OPTION : file or directory of FASTA files to search, one file per species
    -$OUTPUT_OPTION : output directory for search results, one file per species
    -$INFO_OPTION : spreadsheet with source species to use as queries for each target genome
    -$SUMMARY_OPTION : optional tab-delimited text summary file
    -$LIMIT_OPTION : only search this many target FASTA files
    -$TEST_OPTION : do not launch commands or write files, only print what would have run
    -$FORCE_OPTION : overwrite output FASTA in '-$OUTPUT_OPTION' and summary file in '-$SUMMARY_OPTION', if they exist (otherwise skip existing output FASTA files and append to summary file)

HELP

    print STDERR $HELP;
}

&main();
