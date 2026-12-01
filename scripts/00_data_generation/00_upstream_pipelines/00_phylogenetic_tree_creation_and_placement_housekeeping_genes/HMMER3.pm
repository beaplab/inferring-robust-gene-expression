package HMMER3;

use warnings;
use strict;

# core Perl modules
use IPC::Run;

# modules in this distribution
use Constants qw ($NEWLINE_ESCAPE_SEQUENCE $HMMBUILD_EXECUTABLE_PATH $HMMSEARCH_EXECUTABLE_PATH @HMMSEARCH_ARGUMENTS
                  $HMMSEARCH_GATHERING_THRESHOLD_ARGUMENT);

# build an HMM from a multiple sequence alignment 
sub build_hmm
{
    my ($output_hmm_file, $input_file, $test) = @_;

    my @hmmbuild_command = ($HMMBUILD_EXECUTABLE_PATH, $output_hmm_file, $input_file);
    my $hmmbuild_command = join(" ", @hmmbuild_command); 
    
    print STDOUT "$hmmbuild_command\n";
    
    if (not $test)
    {
	&IPC::Run::run(\@hmmbuild_command) || die __PACKAGE__ . ": ERROR: could not run '$hmmbuild_command': $?";
    }
}

# search a set of HMMs contained in a single input file against a target FASTA database and return a hash of sequences,
# their associated best 1 domain E-value, and the number of positions in the HMM included in the aligned hit
sub run_and_parse_hmmer
{
    my ($query_hmm_file, $target_sequence_database, $gathering_threshold, $test) = @_;

    my @arguments_to_use = @HMMSEARCH_ARGUMENTS;

    if ($gathering_threshold)
    {
	push(@arguments_to_use, $HMMSEARCH_GATHERING_THRESHOLD_ARGUMENT);
    }
    
    my @hmmsearch_command = ($HMMSEARCH_EXECUTABLE_PATH, @arguments_to_use, $query_hmm_file, $target_sequence_database);
    my $hmmsearch_command = join(" ", @hmmsearch_command);

    print STDOUT "$hmmsearch_command\n";

    if ($test)
    {
	return;
    }
    
    my $hmmsearch_output;

    &IPC::Run::run(\@hmmsearch_command, ">", \$hmmsearch_output) || die __PACKAGE__ . ": ERROR could not run " .
	"'$hmmsearch_command': $?";

    my @output_lines = split($NEWLINE_ESCAPE_SEQUENCE, $hmmsearch_output);
    
    my %e_values = ();
    my %hmm_coverage_lengths = ();
    my %target_headers = ();
    
    my ($current_query_hmm, $current_target_name, $current_target_header);

    # whether we are currently reading sequence E-values for a query
    my ($reading_e_values, $reading_coordinates) = (0, 0);

    for (my $index = 0; $index < scalar(@output_lines); $index++)    
    {
	# start of section listing hits by sequence for this query
	if ($output_lines[$index] =~ /^Query:/)
	{
	    (undef, $current_query_hmm, undef) = split(/\s+/, $output_lines[$index]);

	    $reading_e_values = 1;
	    
	    # skip the four-line header for the list of hits
	    $index += 4;
	}
	elsif ($output_lines[$index] =~ /------ inclusion threshold ------/)
	{
	    $reading_e_values = 0;
	}
	elsif ($output_lines[$index] =~ /^Domain annotation for each sequence/)
	{
	    $reading_e_values = 0;
	    $reading_coordinates = 1;
	}
	elsif ($output_lines[$index] =~ /^Internal pipeline statistics summary/)
	{
	    $reading_coordinates = 0;
	}
	elsif ($reading_e_values && $output_lines[$index] =~ /^\s+\d/)
	{
	    my ($best_1_domain_e_value, $target_name);

	    (undef, undef, undef, undef, $best_1_domain_e_value, undef, undef, undef, undef, $target_name, undef) =
		split(/\s+/, $output_lines[$index]);

	    $e_values{$current_query_hmm}->{$target_name} = $best_1_domain_e_value;
	}
	elsif ($reading_coordinates && $output_lines[$index] =~ /^>> (.*)/)
	{
	    $current_target_header = $1;
	    
	    ($current_target_name, undef) = split(/\s/, $current_target_header);

	    # only record targets that passed the inclusion threshold (and thus have an E value recorded)
	    if (defined $e_values{$current_query_hmm}->{$current_target_name})
	    {
		# record the header to retrieve the sequence ID later
		$target_headers{$current_query_hmm}->{$current_target_name} = $current_target_header;

		# in the rare case that no individual domains met the E value threshold, but the full sequence did, no domain
		# hits will be reported; in order to avoid returning empty coverage results, initialize the coverage length
		# to be zero (which will later be overwritten when an individual domain hit is recorded)
		$hmm_coverage_lengths{$current_query_hmm}->{$current_target_name} = 0;
	    }
	    
	    # skip the two-line header for the list of domain hits
	    $index += 2;
	}
	elsif ($reading_coordinates && $output_lines[$index] =~ /^\s+\d/ &&
	       # skip targets that did not pass the inclusion threshold (and thus have no E value recorded)
	       defined $e_values{$current_query_hmm}->{$current_target_name})
	{
	    my ($e_value, $hmm_from, $hmm_to);
	    
	    (undef, undef, undef, undef, undef, undef, $e_value, $hmm_from, $hmm_to, undef) =
		split(/\s+/, $output_lines[$index]);
	    
	    # note that if there are two or more hits with identical E-values, this will end up selecting the last such hit;
	    # this is not really an issue, since we are looking for coordinates for a single hit, and there is no
	    # straightforward way to choose among hits with identical E-values
	    if ($e_value == $e_values{$current_query_hmm}->{$current_target_name})
	    {
		# coverage length calculation assumes hmmsearch output coordinates are 1-based
		$hmm_coverage_lengths{$current_query_hmm}->{$current_target_name} = $hmm_to - $hmm_from + 1;
	    }
	}
    }

    return \%e_values, \%hmm_coverage_lengths, \%target_headers;
}

1;

