package Table;

use warnings;
use strict;

# core Perl modules
use File::Copy;

# modules in this distribution
use Constants qw ($DIRECTORY_DELIMITER $TEMPORARY_SPREADSHEET_FILE $SPREADSHEET_DELIMITER);

sub get_column_header_indices
{
    my ($column_names, $header_line) = @_;
    
    my %column_header_indices = ();

    foreach my $column_name (@$column_names)
    {
	$column_header_indices{$column_name} = -1;
    }

    chomp $header_line;

    my @header_columns = split($SPREADSHEET_DELIMITER, $header_line);

    for (my $column_index = 0; $column_index < scalar(@header_columns); $column_index++)
    {
	if (defined $column_header_indices{$header_columns[$column_index]})
	{
	    if ($column_header_indices{$header_columns[$column_index]} == -1)
	    {
		$column_header_indices{$header_columns[$column_index]} = $column_index;
	    }
	    else
	    {
		die __PACKAGE__ . ": ERROR: column '$header_columns[$column_index]' defined twice, at column " .
		    "$column_header_indices{$header_columns[$column_index]} and $column_index for header: '$header_line'";
	    }
	}
    }

    foreach my $column_name (keys %column_header_indices)
    {
	if ($column_header_indices{$column_name} == -1)
	{
	    die __PACKAGE__ . ": ERROR: column name '$column_name' not found when parsing header: '$header_line'";
	}
    }

    return %column_header_indices;
}

sub add_or_replace_data
{
    my ($index_column, $data, $spreadsheet_file) = @_;
    
    # first pass through data, getting column header names to be added/replaced
    my %add_or_replace_column_names = ();

    foreach my $index (keys %{$data})
    {
	foreach my $column_name (keys %{$data->{$index}})
	{
	    $add_or_replace_column_names{$column_name} = 1;
	}
    }

    open(INPUT, $spreadsheet_file) || die __PACKAGE__ . ": ERROR: could not open file '$spreadsheet_file' for read";
    open(OUTPUT, ">", $TEMPORARY_SPREADSHEET_FILE) || die __PACKAGE__ . ": ERROR: could not open file " .
	"'$TEMPORARY_SPREADSHEET_FILE' for write";

    # determine which column names in incoming data are new
    my $input_header = <INPUT>;

    chomp $input_header;

    my @input_columns = split($SPREADSHEET_DELIMITER, $input_header);

    foreach my $column_name (@input_columns)
    {
	delete $add_or_replace_column_names{$column_name};
    }

    # print out new header, conserving order of previous columns, with new column names added in alphabetical order
    push(@input_columns, sort keys %add_or_replace_column_names);
    print OUTPUT join($SPREADSHEET_DELIMITER, @input_columns) . "\n";

    # map column names to column indices
    my %column_names_to_indices = ();

    for (my $index = 0; $index < scalar(@input_columns); $index++)
    {
	if (defined $column_names_to_indices{$input_columns[$index]})
	{
	    die __PACKAGE__ . ": ERROR: duplicated column name '$input_columns[$index]' in spreadsheet";
	}

	$column_names_to_indices{$input_columns[$index]} = $index;
    }

    undef @input_columns;

    if (not defined $column_names_to_indices{$index_column})
    {
	die __PACKAGE__ . ": ERROR: index column '$index_column' is not a column in the spreadsheet";
    }

    # go through current spreadsheet, adding or replacing data when necessary
    while (<INPUT>)
    {
	chomp;

	my @row_data = split($SPREADSHEET_DELIMITER);
	my $row_index = $row_data[$column_names_to_indices{$index_column}];

	if (defined $row_index && defined $data->{$row_index})
	{
	    foreach my $column_name (keys %{$data->{$row_index}})
	    {
		$row_data[$column_names_to_indices{$column_name}] = $data->{$row_index}->{$column_name};
	    }
	}

	# second pass, ensure no undefined data entries in each row
	for ($row_index = 0; $row_index < scalar(@row_data); $row_index++)
	{
	    if (not defined $row_data[$row_index])
	    {
		$row_data[$row_index] = "";
	    }
	}
	
	print OUTPUT join($SPREADSHEET_DELIMITER, @row_data) . "\n";
	
	undef @row_data;
    }

    close INPUT || die __PACKAGE__ . ": ERROR: could not close file '$spreadsheet_file' after read";
    close OUTPUT || die __PACKAGE__ . ": ERROR: could not close file '$TEMPORARY_SPREADSHEET_FILE' after write";

    &File::Copy::move($TEMPORARY_SPREADSHEET_FILE, $spreadsheet_file) || die __PACKAGE__ . ": ERROR: could not overwrite file " .
	"'$spreadsheet_file'";
}

sub add_rows_with_new_index_column
{
    my ($old_index_column, $new_index_column, $spreadsheet_file, $data) = @_;
    
    open(INPUT, $spreadsheet_file) || die __PACKAGE__ . ": ERROR: could not open '$spreadsheet_file' for read";
    open(OUTPUT, ">", $TEMPORARY_SPREADSHEET_FILE) || die __PACKAGE__ . ": ERROR: could not open '$TEMPORARY_SPREADSHEET_FILE' " .
	"for write";

    # get columns in current spreadsheet, add new index column
    my $input_header = <INPUT>;

    chomp $input_header;

    my @input_columns = split($SPREADSHEET_DELIMITER, $input_header);

    push(@input_columns, $new_index_column);

    print OUTPUT join($SPREADSHEET_DELIMITER, @input_columns) . "\n";

    # map column names to column indices
    my %column_names_to_indices = ();

    for (my $index = 0; $index < scalar(@input_columns); $index++)
    {
	if (defined $column_names_to_indices{$input_columns[$index]})
	{
	    die __PACKAGE__ . ": ERROR: duplicated column name '$input_columns[$index]' in spreadsheet";
	}

	$column_names_to_indices{$input_columns[$index]} = $index;
    }

    undef @input_columns;

    if (not defined $column_names_to_indices{$old_index_column})
    {
	die __PACKAGE__ . ": ERROR: old index column '$old_index_column' is not a column in the spreadsheet";
    }

    # go through current spreadsheet, adding rows based on the old/new index columns
    while (<INPUT>)
    {
	chomp;

	my @row_data = split($SPREADSHEET_DELIMITER);
	my $row_index = $row_data[$column_names_to_indices{$old_index_column}];

	if (defined $data->{$row_index})
	{
	    foreach my $new_row_entry (@{$data->{$row_index}})
	    {
		$row_data[$column_names_to_indices{$new_index_column}] = $new_row_entry;

		print OUTPUT join($SPREADSHEET_DELIMITER, @row_data) . "\n";
	    }
	}
	else
	{
	    print OUTPUT join($SPREADSHEET_DELIMITER, @row_data) . "\n";
	}
	
	undef @row_data;
    }

    undef %column_names_to_indices;
    
    close INPUT || die __PACKAGE__ . ": ERROR: could not close file '$spreadsheet_file' after read";
    close OUTPUT || die __PACKAGE__ . ": ERROR: could not close file '$TEMPORARY_SPREADSHEET_FILE' after write";

    &File::Copy::move($TEMPORARY_SPREADSHEET_FILE, $spreadsheet_file) || die __PACKAGE__ . ": ERROR: could not overwrite " .
	"'$spreadsheet_file'";
}

1;
