package Qsub;

use warnings;
use strict;

# core Perl modules
use IPC::Run;

# modules in this distribution
use Constants qw ($DIRECTORY_DELIMITER $TEMPORARY_DIRECTORY $NEWLINE_ESCAPE_SEQUENCE $QSUB_EXECUTABLE_PATH
                  $QSTAT_EXECUTABLE_PATH @QSTAT_ARGUMENTS $QSTAT_USERNAME_ARGUMENT $TIME_EXECUTABLE_PATH $TIME_ARGUMENTS %QSTAT_JOB_STATUSES_TO_IGNORE);

# to ensure that the pseudo-random number generator is only seeded once
my $srand_called = 0;

sub submit_job
{
    my ($job_unique_id, $command, $queue, $job_name, $working_directory, $threads, $mpi, $test) = @_;

    my $script_file = $TEMPORARY_DIRECTORY . $DIRECTORY_DELIMITER . $job_unique_id;

    if (-e $script_file)
    {
	die __PACKAGE__ . ": ERROR: '$script_file' already exists";
    }

    my $script_contents = <<SCRIPT_CONTENTS;
#!/bin/bash
#\$ -S /bin/bash
#\$ -q $queue
#\$ -N $job_name
#\$ -m n
#\$ -j y
#\$ -V
#\$ -cwd

SCRIPT_CONTENTS

    if ($threads > 1)
    {
	# mpi threading
	if ($mpi)
	{
	    $script_contents .= "#\$ -pe openmpi $threads\n\n";
	}
	# standard threading
	else
	{
	    $script_contents .= "#\$ -pe thread $threads\n\n";
	}

	$script_contents .= "#\$ -R y\n\n";
    }

    if ($working_directory)
    {
	$script_contents .= "cd $working_directory\n\n";
    }

    if ($mpi)
    {
	$script_contents .= "mpirun -np $threads ";
    }
    else
    {
	$script_contents .= "$TIME_EXECUTABLE_PATH $TIME_ARGUMENTS ";
    }

    $script_contents .= $command . "\n";

    if ($test)
    {
	print $script_contents . "\n";
    }
    else
    {
	open(OUTPUT, ">", $script_file) || die __PACKAGE__ . ": ERROR: could not open file '$script_file' for write";

	print OUTPUT $script_contents;
	
	close OUTPUT || die __PACKAGE__ . ": ERROR: could not open file '$script_file' after write";
	
	&IPC::Run::run([$QSUB_EXECUTABLE_PATH, $script_file]) || die __PACKAGE__ . ": ERROR: could not run " .
	    "'qsub $script_file': $?";
    }
}

sub generate_unique_id
{
    if (not $srand_called)
    {
	srand(time() ^ ($$ + ($$ << 15)));

	$srand_called = 1;
    }

    my $script_name = $0;

    my @tokens = split($DIRECTORY_DELIMITER, $script_name);

    my $final_token = pop @tokens;

    my $script_unique_id = $final_token . "." . int(rand() * 100000000000000);

    undef @tokens;

    return $script_unique_id;
}

sub get_jobs_on_cluster
{
    my ($test) = @_;
    
    my %jobs_on_cluster = ();

    # in case the scripts are tested on a machine that does not have qsub/qstat installed
    if ((not -e $QSTAT_EXECUTABLE_PATH) && $test)
    {
	print STDERR __PACKAGE__ . ": WARNING: qstat executable does not exist, could not retrieve list of running jobs\n";

	return %jobs_on_cluster;
    }
    
    my $username = getpwuid($<);

    my $current_job_id = -1;
    
    my $status;

    &IPC::Run::run([$QSTAT_EXECUTABLE_PATH, @QSTAT_ARGUMENTS, $QSTAT_USERNAME_ARGUMENT, $username], ">", \$status) ||
	die __PACKAGE__ . ": ERROR: could not run 'qstat': $?";

    foreach my $job_line (split($NEWLINE_ESCAPE_SEQUENCE, $status))
    {
	chomp $job_line;
	
	if ($job_line =~ /^\d/)
	{
	    my ($job_id, $priority, $job_name, $job_username, $status, $date, $time, $queue, $slots, undef) =
		split(/\s+/, $job_line);

	    if (defined $QSTAT_JOB_STATUSES_TO_IGNORE{$status})
	    {
		$current_job_id = -1;
	    }
	    else
	    {
		$current_job_id = $job_id;
	    }
	}
	elsif ($job_line =~ /Full jobname:\s+(.*)/ && $current_job_id != -1)
	{
	    $jobs_on_cluster{$1} = $current_job_id;
	}
    }

    return %jobs_on_cluster;
}

1;
