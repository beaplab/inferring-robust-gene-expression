#!/usr/bin/env perl

use warnings;
use strict;
# necessary for using FileCache
no strict 'refs';

# core Perl modules
use FileCache;
# for checking whether mkdir failed because the directory exists
use Errno qw (EEXIST);

# in order to search for modules in the directory where this script is located
use File::Basename;
use Cwd;
use lib dirname (&Cwd::abs_path(__FILE__));

# modules in this distribution
use GetOptions;
use Constants qw ($DIRECTORY_DELIMITER $GUNZIP_EXECUTABLE_PATH $LASTAL_EXECUTABLE_PATH @LASTAL_ARGUMENTS
                  $FASTA_HEADER_TAXON_NAME_DELIMITER $FORWARD_READ_SUFFIX $REVERSE_READ_SUFFIX 
                  $MERGED_READ_SUFFIX $LASTAL_FORWARD_ORIENTATION $LASTAL_REVERSE_ORIENTATION 
                  $LASTAL_MIN_AA_OVERLAP_TO_JOIN_PAIRS $OUTPUT_FASTA_EXTENSION
                  $GAPPA_MULTIPLICITY_WEIGHT_SPECIFIER $GAPPA_MULTIPLICITY_FASTA_HEADER_DELIMITER);

# names of command line options
my $HELP_OPTION = 'help';
my $INPUT_OPTION = 'input';
my $TARGET_OPTION = 'target';
my $OUTPUT_OPTION = 'output';
my $HEAD_OPTION = 'head';
my $FORCE_OPTION = 'force';
my $TEST_OPTION = 'test';

# types for command line options; see 'Getopt::Long' Perl documentation for information on option types
my %OPTION_TYPES = ($HELP_OPTION => '',
		    $INPUT_OPTION => '=s',
		    $TARGET_OPTION => '=s',
		    $OUTPUT_OPTION => '=s',
		    $HEAD_OPTION => '=i',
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

    if (not -d $args{$OUTPUT_OPTION})
    {
	die "ERROR: '$args{$OUTPUT_OPTION}' is not a directory\n";
    }

    # retrieve the input file name (without .gz extension) in order to name the output file
    my @directory_tokens = split($DIRECTORY_DELIMITER, $args{$INPUT_OPTION});
    
    my $input_file_name = pop @directory_tokens;

    my @file_name_tokens = split(/\./, $input_file_name);

    pop @file_name_tokens;

    my $input_file_name_uncompressed = join(".", @file_name_tokens);

    pop @file_name_tokens;
    
    my $input_sample_name = join(".", @file_name_tokens);
    
    my $lastal_pipe_command = join(" ", ($GUNZIP_EXECUTABLE_PATH, "-c",
					 $args{$INPUT_OPTION},
					 "|",
					 $LASTAL_EXECUTABLE_PATH,
					 @LASTAL_ARGUMENTS,
					 $args{$TARGET_OPTION},
					 "|"));

    print STDOUT "running lastal as piped input stream:\n$lastal_pipe_command\n";
    
    if ($args{$TEST_OPTION})
    {
	exit;
    }

    open(INPUT, $lastal_pipe_command) || die "ERROR: could not open input pipe '$lastal_pipe_command' for read";

    my %output_files_by_gene = ();
				  
    my ($mapped_read_pairs, $accepted_read_pairs, $merged_read_pairs, $mapped_singletons) = (0, 0, 0, 0);
    my %genes_mapped = ();
    
    my $reading_mappings = 0;
    
    while (not eof(INPUT))
    {
	if (not $reading_mappings)
	{
	    my $next_line = <INPUT>;
	    
	    if ($next_line =~ /^# batch 0/)
	    {
		$reading_mappings = 1;
	    }
	}

	if ($reading_mappings)
	{
	    my ($forward_read_name, $forward_sequences, $forward_orientations) = &parse_one_read(\*INPUT);
	    my ($reverse_read_name, $reverse_sequences, $reverse_orientations) = &parse_one_read(\*INPUT);

	    # skip to the next batch if there are no mappings
	    if (not (defined $forward_read_name || defined $reverse_read_name))
	    {
		next;
	    }

	    # keep track of mapped/accepted read pairs and singletons
	    my ($read_pair_mapped, $read_pair_accepted, $read_pair_merged, $singleton_mapped) = (0, 0, 0, 0);

	    # if both read pairs are mapped, ensure that the read names match
	    if (defined $forward_read_name && defined $reverse_read_name)
	    {
		if ($forward_read_name ne $reverse_read_name)
		{
		    die "ERROR: forward and reverse read names do not match in consecutive batches: '$forward_read_name' and " .
			"'$reverse_read_name'";
		}

		$read_pair_mapped = 1;
 	    }

	    # collect the list of genes against which the reads were mapped
	    my %read_pair_genes_mapped = ();
	    
	    foreach my $gene_name (keys %$forward_sequences, keys %$reverse_sequences)
	    {
		$read_pair_genes_mapped{$gene_name} = 1;
	    }

	    # keep track of accepted mappings for printing
	    my %accepted_mappings = ();

	    foreach my $gene_name (keys %read_pair_genes_mapped)
	    {
		# if both reads were mapped, only accept pairs that map to the same gene in opposite orientations
		if ($read_pair_mapped)
		{
		    if (defined $forward_sequences->{$gene_name} && defined $reverse_sequences->{$gene_name} &&
			$forward_orientations->{$gene_name} ne $reverse_orientations->{$gene_name})
		    {
			# check whether the forward and reverse amino acid sequences overlap; if so, merge them
			# and output a single sequence
			my $concatenated_sequence;

			# concatenate the forward and reverse sequences (separated by a space) in the order they are mapped
			# to the target protein sequence
			if ($forward_orientations->{$gene_name} eq $LASTAL_FORWARD_ORIENTATION)
			{
			    $concatenated_sequence = join(" ", ($forward_sequences->{$gene_name},
								$reverse_sequences->{$gene_name}));
			}
			else
			{
			    $concatenated_sequence = join(" ", ($reverse_sequences->{$gene_name},
								$forward_sequences->{$gene_name}));
			}

			# identify the overlap, if any, between the two sequences
			$concatenated_sequence =~ /(\S+) \1/;

			my $overlapping_sequence = $1 || "";

			# if the length of the overlapping sequence meets the cutoff, merge the read pairs
			if (length($overlapping_sequence) >= $LASTAL_MIN_AA_OVERLAP_TO_JOIN_PAIRS)
			{
			    $accepted_mappings{$gene_name}->{$forward_read_name . $MERGED_READ_SUFFIX} =
				substr($concatenated_sequence, 0, $-[1]) . $overlapping_sequence .
				substr($concatenated_sequence, $+[1] + length($overlapping_sequence) + 1);

			    $read_pair_merged = 1;
			}
			# otherwise keep the read pair sequences separate
			else
			{
			    $accepted_mappings{$gene_name}->{$forward_read_name . $FORWARD_READ_SUFFIX} =
				$forward_sequences->{$gene_name};
			    $accepted_mappings{$gene_name}->{$reverse_read_name . $REVERSE_READ_SUFFIX} =
				$reverse_sequences->{$gene_name};
			}

			$read_pair_accepted = 1;
		    }
		}
		# if only one read of the pair was mapped, accept it as a singleton mapping
		else
		{
		    if (defined $forward_sequences->{$gene_name})
		    {
			$accepted_mappings{$gene_name}->{$forward_read_name . $FORWARD_READ_SUFFIX} =
			    $forward_sequences->{$gene_name};
			
			$singleton_mapped = 1;
		    }
		    else
		    {
			$accepted_mappings{$gene_name}->{$reverse_read_name . $REVERSE_READ_SUFFIX} =
			    $reverse_sequences->{$gene_name};
			
			$singleton_mapped = 1;
		    }
		}
	    }

	    if ($read_pair_accepted || $singleton_mapped)
	    {
		# downweight this read by the number of different genes to which it mapped
		my $read_weight = 1 / scalar(keys %accepted_mappings);

		# print accepted mappings to the appropriate file by gene
		foreach my $gene_name (keys %accepted_mappings)
		{
		    my $output_filehandle;
		    
		    if (not defined $output_files_by_gene{$gene_name})
		    {
			my $output_directory = $args{$OUTPUT_OPTION} . $DIRECTORY_DELIMITER . $gene_name;

			if (not -d $output_directory)
			{
			    print STDOUT "mkdir $output_directory\n";
			    
			    my $mkdir_result = mkdir $output_directory;

			    # if mkdir returns an error, die only if it is not because the directory exists (although
			    # we just checked if it exists, the check and mkdir are not atomic, so another instance
			    # of this script might have made the directory in the interim)
			    if ((not $mkdir_result) && (not $!{EEXIST}))
			    {
				die "ERROR: could not mkdir '$output_directory'";
			    }
			}
			
			$output_files_by_gene{$gene_name} =  $output_directory . $DIRECTORY_DELIMITER .
			    $input_file_name_uncompressed;

			# if the previous file exists and force is not specified, open it in append mode
			if (-e $output_files_by_gene{$gene_name} && (not $args{$FORCE_OPTION}))
			{
			    $output_filehandle = &FileCache::cacheout(">>", $output_files_by_gene{$gene_name});
			}
			# if the file dos not exist or force is specified, open in write mode (erasing current contents
			# if the file exists)
			else
			{
			    $output_filehandle = &FileCache::cacheout(">", $output_files_by_gene{$gene_name});
			}
		    }
		    else
		    {
			$output_filehandle = &FileCache::cacheout($output_files_by_gene{$gene_name});
		    }
		    
		    # downweight unmerged paired read mappings, as they represent a single original DNA/RNA fragment
		    my $current_read_weight = $read_weight / scalar(keys %{$accepted_mappings{$gene_name}});
		    
		    foreach my $read_name (sort { lc($a) cmp lc($b) } keys %{$accepted_mappings{$gene_name}})
		    {
			print { $output_filehandle } ">" . $input_sample_name . "_" . $read_name .
			    $GAPPA_MULTIPLICITY_FASTA_HEADER_DELIMITER .
			    $GAPPA_MULTIPLICITY_WEIGHT_SPECIFIER . $current_read_weight .
			    $GAPPA_MULTIPLICITY_FASTA_HEADER_DELIMITER . "\n";
			print { $output_filehandle } $accepted_mappings{$gene_name}->{$read_name} . "\n";
		    }

		    # add to the global list for all reads (for producing a summary at the end)
		    $genes_mapped{$gene_name} = 1;
		}
	    }

	    if ($read_pair_mapped)
	    {
		$mapped_read_pairs++;
		
		if ($read_pair_accepted)
		{
		    $accepted_read_pairs++;

		    if ($read_pair_merged)
		    {
			$merged_read_pairs++;
		    }
		}
	    }
	    elsif ($singleton_mapped)
	    {
		$mapped_singletons++;
	    }

	    if ($args{$HEAD_OPTION} && $accepted_read_pairs + $mapped_singletons == $args{$HEAD_OPTION})
	    {
		print STDOUT "reached $args{$HEAD_OPTION} passing mapped reads/pairs, stopping\n";

		last;
	    }
	}
    }

    # modify standard filehandle close error checking because of piped input
    if (not close INPUT)
    {
	# from Perl documentation on close: "If the only problem was that the program exited non-zero,
	# $! will be set to 0"
	if ($!)
	{
	    die "ERROR: could not close input pipe '$lastal_pipe_command' after read: $!";
	}
    }

    print STDOUT "$mapped_read_pairs mapped read pairs\n$accepted_read_pairs passing read pairs\n" .
	"$merged_read_pairs passing read pairs with at least 1 merged output sequence\n" .
	"$mapped_singletons mapped/passing singletons\n";
    print STDOUT scalar(keys %genes_mapped) . " genes with >= 1 passing read\n";
}

sub parse_one_read
{
    my ($input_filehandle) = @_;
    
    my $top_score;
    my %sequences = ();
    my %orientations = ();
    my $current_read_name;
    
    while (<$input_filehandle>)
    {
	if (/^a score=(\d+)/)
	{
	    my $score = $1;

	    # only keep mappings for the top score for this read; top-scoring hits are listed first
	    if ((not defined $top_score) || $score == $top_score)
	    {
		$top_score = $score;
		
		my $target_line = <$input_filehandle>;
		
		my (undef, $target_name, undef) = split(/\s+/, $target_line);
		
		my ($gene_name, undef) = split($FASTA_HEADER_TAXON_NAME_DELIMITER, $target_name);
		
		my $query_line = <$input_filehandle>;

		# only save one sequence per query read / target gene pair (other pairs with scores matching
		# the top score will not be used)
		if (defined $sequences{$gene_name})
		{
		    next;
		}

		chomp $query_line;

		my (undef, $read_name, undef, undef, $orientation, undef, $sequence) = split(/\s+/, $query_line);

		if (not defined $current_read_name)
		{
		    $current_read_name = $read_name;
		}
		elsif ($read_name ne $current_read_name)
		{
		    die "ERROR: two different read names in the same batch: '$current_read_name' and '$read_name'";
		}

		# remove gaps and frame shifts from the sequence that will be printed
		$sequence =~ s/[^A-Za-z]//g;

		$sequences{$gene_name} = $sequence;
		$orientations{$gene_name} = $orientation;
	    }
	}
	elsif (/^# batch \d+/ || /^# Query sequences=\d+/)
	{
	    last;
	}
    }

    return $current_read_name, \%sequences, \%orientations;
}

sub help
{
    my $HELP = <<HELP;
Syntax: $0 -$INPUT_OPTION <fasta> -$TARGET_OPTION <lastdb> -$OUTPUT_OPTION <dir> [-$HEAD_OPTION <int>] [-$FORCE_OPTION] [-$TEST_OPTION]

Map paired end reads in interleaved gzipped FASTA format to a
lastdb-formatted database with lastal. The database should be prepared
with create_LAST_database.pl.

Output mapped reads and their weight, with one uncompressed output
FASTA file per gene. Each read in a paired end is half weight (because
they both come from the same original DNA/RNA fragment). Multiple
mappings with the same score share weight among them.

If both reads in a pair are mapped, only accept pairs that map to the
same gene in opposite orientations.
    
lastal executable: $LASTAL_EXECUTABLE_PATH
lastal arguments: @LASTAL_ARGUMENTS

(The value for the minimum alignment score, -e, is taken from
PhyloSift https://github.com/gjospin/PhyloSift)

    -$HELP_OPTION : print this message
    -$INPUT_OPTION : input paired reads file (interleaved gzipped FASTA format)
    -$TARGET_OPTION : lastdb-formatted database mapping target (the
              database name does not include the extension; for example,
              if the original database was built from a file called
              "database.fasta", the database name is "database")
    -$OUTPUT_OPTION : output directory, one subdirectory per gene, each with one output
              FASTA file named by the input file
    -$HEAD_OPTION : stop after this number of passing mapped reads
    -$FORCE_OPTION : overwrite output files, if they exist (otherwise append)
    -$TEST_OPTION : do not launch commands or write files, only print what would have run
   
HELP

    print STDERR $HELP;
}

&main();
