#!/usr/bin/perl

#This script run S3det out of the fasta file obtained by prepare_MCA_input.pl and uses the index file obtained from the same script to parse S3det output file retrieving a file with the samples coordinates in the selected MCA principal components and another file with the Chromatin Determining Regions

use Getopt::Long;
use Pod::Usage;
use Cwd qw(abs_path getcwd);
use Text::ParseWords qw(shellwords);
use File::Temp ();

=head1 NAME

S3det_interface.pl

=head1 SYNOPSIS

    Usage /path/to/S3det_interface.pl [options] 

     Options:
	   -d		'run_dir' [MANDATORY] directory containing the fasta and index files.
	   -f		'fasta file' [OPTIONAL] file containing the a one-character codification of the analysed regions obtained by prepare_MCA_input.pl (default: it uses the first fasta file  detected in 'run_dir').
	   -x		'index_file' [OPTIONAL] file containing the index file of the analysed regions obtained by prepare_MCA_input.pl (default: it uses the first index file detected in 'run_dir').
	   -o		'output_prefix' [OPTIONAL] prefix added to the output files (default = "")
	   -s		's3det_path' [OPTIONAL] path to S3det (by default uses $PATH)
	   -c		's3det_opts'  [OPTIONAL] quotes delimited string character with the options used for S3det (default = "-v"). See S3det documentation for information about available options
	   -v		displays messages to STDERR with real time information about the ongoing analysis
	   --help	prints this brief help message

=head1 DESCRIPTION

This script run S3det out of the fasta file obtained by prepare_MCA.pl and uses the index file obtained from the same script to parse S3det output file retrieving a file with the samples coordinates in the selected MCA principal components and another file with the Chromatin Determining Regions
prepare_MCA_input.pl script and modified version of S3det should be provided with this script.


=head1 LICENSE

This is free software: you can redistribute it and/or modify
it under the terms of the GNU General Public License as published by
the Free Software Foundation, either version 3 of the License, or
(at your option) any later version.
    
This program is distributed in the hope that it will be useful,
but WITHOUT ANY WARRANTY; without even the implied warranty of
MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
GNU General Public License for more details (<http://www.gnu.org/licenses/>).

=head1 AUTHOR

David Juan (david.juan@upf.edu)>

=cut




$"="\t";

#/Users/dadejuan/SMarsili/eggNOG/getting_ortholog_matrix.pl all /Users/dadejuan/SMarsili/eggNOG/eggNOG_metazoa_species_taxid.txt dataB/ ../../ /Users/dadejuan/SMarsili/tree_to_matrix.R /Users/dadejuan/SMarsili/eggNOG/tax_sciname-reformat.txt


my ($run_dir,$fasta_file,$index_file,$s3det_opts,$out_pre,$s3det_path,$pre_s3det_opts,$opt_help,$file,$axes_number,$clusters_number,$i,$general_out_file,$s3det_file,);
my ($results_file,$out_bed_line,$out_space,$out_CDRs,$line);
my (@tr,@tr2,@reorder_samples,@new_samples,@tmp,@bed_samples,@bed_file_lines,@idx_out_samples,@chrom_space,@out_samples,@CDRs);
my (%variance,%seq_cluster,%CDR_split,%space_out);


$s3det_path='';
$s3det_opts='-v';
# Get commandline arguments
GetOptions (
			'd=s' => \$run_dir,
			'f=s' => \$fasta_file,
			'x=s' => \$index_file,
			'c=s' => \$pre_s3det_opts,
			'o=s' => \$out_pre,
			's=s' => \$s3det_path,
			'v!' => \$verbose,
			'help!' =>  \$opt_help
			) or pod2usage( "Try '$0 --help' for more information." ) && exit;

pod2usage( -verbose => 2 ) if $opt_help || !$run_dir;

$run_dir = abs_path($run_dir) or die "Cannot resolve run directory\n";
if (!$s3det_path) {
    for my $dir (split /:/, $ENV{PATH}) {
        if (-x "$dir/S3det_v2.4.exe") { $s3det_path = $dir; last; }
    }
    die "S3det_v2.4.exe was not found in PATH; supply -s\n" unless $s3det_path;
}
$s3det_path = abs_path($s3det_path) or die "Cannot resolve S3det directory\n";
my @s3det_options = ('-v', defined $pre_s3det_opts ? shellwords($pre_s3det_opts) : ());

if(!$fasta_file || !$index_file)
{
	opendir RUN_DIR, "$run_dir" or die "I couldn't open $run_dir directory\n";
	while(my $file=readdir(RUN_DIR))
	{
		if($file =~/\_collapsed_filtered\.fa/ && -s "$run_dir/$file")
		{
			$fasta_file=$file;
		}elsif($file =~/\_collapsed_filtered\.tab/ && -s "$run_dir/$file")
		{
			$index_file=$file;
		}
	}
	closedir RUN_DIR;
}

die "I couldn't find adequate fasta and index files in $run_dir for running S3det\n" unless $fasta_file && $index_file;

# Rename (never delete) earlier result tables, so they cannot be mistaken for results of a failed run.
sub retire_previous_outputs
{
	for my $file (@_)
	{
		next unless -e $file;
		my ($stale, $n) = ("$file.stale", 1);
		$stale = "$file.stale." . ++$n while -e $stale;
		if (rename $file, $stale) { print STDERR "Earlier result $file does not come from this run; renamed to $stale\n"; }
		else { print STDERR "WARNING: earlier result $file does not come from this run and could not be renamed: $!\n"; }
	}
}

# A finite decimal number as the engine prints it: rejects nan, inf and text.
sub is_finite_number { return defined $_[0] && $_[0] =~ /^[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?$/; }

# Result tables of this run; once their names are known, any failure retires earlier tables of the same name.
my @final_outputs;
END
{
	if ($? != 0 && @final_outputs)
	{
		my $status = $?;
		retire_previous_outputs(@final_outputs);
		$? = $status;
	}
}

if(!$out_pre)
{
	$out_pre=$fasta_file;
	$out_pre=~s/\.\w+$//;
}
$s3det_file=$out_pre.".s3";
$out_space=$out_pre."_chromatin_space.tsv";
$out_CDRs=$out_pre."_CDRs.tsv";
@final_outputs=("$run_dir/$out_space", "$run_dir/$out_CDRs");

my $engine_call = "$s3det_path/S3det_v2.4.exe -i $run_dir/$fasta_file -o $run_dir/$s3det_file ".join(" ", @s3det_options);
if($verbose){print STDERR "RUNNING - Step 1: Running $engine_call\n";}
my $original_dir = getcwd();
chdir $s3det_path or die "Cannot enter S3det directory: $!\n";
my $status = system('./S3det_v2.4.exe', '-i', "$run_dir/$fasta_file", '-o', "$run_dir/$s3det_file", @s3det_options);
chdir $original_dir or die "Cannot restore working directory: $!\n";
die "S3det execution \"$engine_call\" failed\n" unless $status == 0;

if($verbose){print STDERR "RUNNING - Step 2: Extracting S3det results\n";}

# Index file: a header naming the samples, then one region per alignment column.
open BED_FILE, "$run_dir/$index_file" or die "I couldn't open $run_dir/$index_file\n";
while(<BED_FILE>)
{
	chomp;
	@tr=split/\t/;
	if(!@bed_file_lines)
	{
		@bed_samples=split/\|/,$tr[$#tr];
	}
	push @bed_file_lines, $_;
}
close BED_FILE;
my $index_columns = @bed_file_lines - 1;

# Parse the whole engine output, then validate it before writing any table:
# a failed, partial or inconsistent analysis must never yield result files.
my (%coords, %marker, @removed, $similarity, $initial_positions, $final_positions, $informative);
open RESULTS_FILE, "$run_dir/$s3det_file" or die "I couldn't open $run_dir/$s3det_file\n";
while(<RESULTS_FILE>)
{
	s/\r?\n\z//;	# line endings must never reach an output field
	if(/^SeqCoord:\s+(\S+)\s+(.*\S)/){$coords{$1}=[split /\s+/, $2];}
	elsif(/^UI: Initial number of positions: (\d+)$/){$initial_positions=$1;}
	elsif(/^UI: Final number of positions after removing gappy columns: (\d+)$/){$final_positions=$1;}
	elsif(/^UI: Number of axes selected: (\d+)$/){$axes_number=$1;}
	elsif(/^UI: Percentage of variance explained by the axis (\d+)  \(selected\): (\S+) %/){$variance{$1}=$2;}
	elsif(/^UI: Percentage of initial variance considered informative: (\S+) %/){$informative=$1;}
	elsif(/^UI: Number of outliers: \(<(\d+)%/){$similarity=$1;}
	elsif(/^OUT: (.+)$/){push @removed, $1;}
	elsif(/^(SC|GD|PR): (YES|NO)$/){$marker{$1}=$2;}
	elsif(/^UI: Number of groups selected: (\d+)$/){$clusters_number=$1;}
	elsif(/^CL\:\s+(\S+)\s+(\d+)$/){$seq_cluster{$1}=$2;}
	elsif(/^RE:/)
	{
		s/\(rank\:\d+\)//ig;
		@tr=split/\s+/;
		$CDR_split{$tr[1]}=join("|", @tr[5..$#tr]);
		$CDR_split{$tr[1]}=~s/\_$//;
	}
}
close RESULTS_FILE;

# Samples dropped by the engine's identity filter would make the two tables describe different sample sets.
if(@removed)
{
	die "S3det removed ".scalar(@removed)." sample(s) as outliers (less than ".(defined $similarity ? $similarity : '?').
	    "% identity to every other sample): ".join(", ", @removed)."\n".
	    "The results would describe a different sample set from the input, so no tables were written.\n".
	    "Remove these samples, or change the identity threshold with S3det option -s (0 disables the filter).\n";
}
die "No stable clustering was detected\n" if ($marker{SC} || '') eq 'NO';
die "S3det found fewer than two groups large enough for the analysis; CDRs were not computed\n" if ($marker{GD} || '') eq 'NO';
die "S3det output is incomplete: clustering or CDR prediction did not finish\n"
	unless ($marker{SC} || '') eq 'YES' && ($marker{GD} || '') eq 'YES' && defined $marker{PR};

# CDR positions are alignment columns, so the alignment must match the index file column for column.
die "S3det output lacks the alignment length\n" unless defined $initial_positions;
die "The alignment has $initial_positions columns but $index_file describes $index_columns regions\n"
	unless $initial_positions == $index_columns;
die "S3det removed alignment columns as gappy; CDR positions cannot be mapped to regions\n"
	unless defined $final_positions && $final_positions == $initial_positions;

die "S3det output reports no selected axis\n" unless $axes_number && $axes_number >= 1;
for my $axis (1..$axes_number)
{
	die "S3det output lacks the variance explained by axis $axis\n" unless defined $variance{$axis};
	die "S3det reported an invalid variance for axis $axis: $variance{$axis}\n"
		unless is_finite_number($variance{$axis}) && $variance{$axis} >= 0 && $variance{$axis} <= 100;
}
# Per-axis percentages must add up to the reported total for the selected axes; running (cumulative)
# values, as older engines printed, would not. The engine prints six significant digits.
die "S3det output lacks the variance of the selected axes\n" unless is_finite_number($informative);
my $variance_sum = 0;
$variance_sum += $variance{$_} for 1..$axes_number;
die "S3det per-axis variances sum to $variance_sum%, not the reported total of $informative%\n"
	if abs($variance_sum - $informative) > 0.001 * ($axes_number + 1);

# The analyzed samples must be exactly the samples of the index file, each with valid coordinates.
my %expected = map { $_ => 1 } @bed_samples;
foreach my $sample (@bed_samples)
{
	die "S3det output lacks coordinates or a cluster for sample $sample\n" unless $coords{$sample} && defined $seq_cluster{$sample};
	die "S3det printed ".scalar(@{$coords{$sample}})." coordinates for sample $sample but selected $axes_number axes\n"
		if @{$coords{$sample}} < $axes_number;
	for my $value (@{$coords{$sample}}[0..$axes_number-1])
	{
		die "S3det reported an invalid coordinate for sample $sample: $value\n" unless is_finite_number($value);
	}
}
foreach (keys %coords, keys %seq_cluster)
{
	die "S3det output contains sample $_, which is absent from $index_file\n" unless $expected{$_};
}

# The reported number of groups must match the assignments, numbered 1..k.
my %groups = map { $seq_cluster{$_} => 1 } @bed_samples;
die "S3det output lacks the number of selected groups\n" unless defined $clusters_number;
die "S3det reported $clusters_number groups but assigned samples to ".scalar(keys %groups)."\n"
	unless keys(%groups) == $clusters_number;
foreach (keys %groups)
{
	die "S3det assigned a sample to group $_, outside 1..$clusters_number\n" unless $_ >= 1 && $_ <= $clusters_number;
}

@idx_out_samples=sort{$seq_cluster{$bed_samples[$a]}<=>$seq_cluster{$bed_samples[$b]}}0 .. $#bed_samples;
@out_samples=@bed_samples[@idx_out_samples];

# Build and check every CDR row before opening either table.
my @cdr_rows;
foreach my $position (sort {$a<=>$b} keys %CDR_split)
{
	die "S3det reported an invalid CDR position: $position\n"
		unless $position =~ /^\d+$/ && $position >= 1 && $position <= $index_columns;
	my @fields = split /\t/, $bed_file_lines[$position];
	die "The index line for alignment column $position has ".scalar(@fields)." fields; at least 4 are expected\n" unless @fields >= 4;
	my @states = split /\|/, $fields[3];
	die "The index line for alignment column $position lists ".scalar(@states)." states for ".scalar(@bed_samples)." samples\n"
		unless @states == @bed_samples;
	die "S3det reported no cluster split for CDR position $position\n" unless length $CDR_split{$position};
	push @cdr_rows, join("\t", @fields[0..2], $CDR_split{$position}, @states[@idx_out_samples]);
}
if($marker{PR} eq 'NO'){print STDERR "S3det predicted no CDRs; the CDR table contains only its header\n";}

# Write both tables to temporary files in the run directory; publish them by renaming only when both are complete.
my %temporary = map { $_ => File::Temp->new(DIR => $run_dir, TEMPLATE => ".$_.XXXXXX", UNLINK => 1) } ($out_space, $out_CDRs);
my $space = $temporary{$out_space};
print {$space} join("\t", "#Sample", (map {"PC$_ ($variance{$_}%)"} 1..$axes_number), "Cluster"), "\n";
foreach (@out_samples)
{
	print {$space} join("\t", $_, @{$coords{$_}}[0..$axes_number-1], "Cluster_$seq_cluster{$_}"), "\n";
}
my $cdrs = $temporary{$out_CDRs};
print {$cdrs} join("\t", "#Chr", "Start", "End", "ClustersSplit", @out_samples), "\n";
print {$cdrs} "$_\n" foreach @cdr_rows;
foreach my $name ($out_space, $out_CDRs)
{
	close $temporary{$name} or die "Cannot write $run_dir/$name: $!\n";
}
foreach my $name ($out_space, $out_CDRs)
{
	rename $temporary{$name}->filename, "$run_dir/$name" or die "Cannot publish $run_dir/$name: $!\n";
}
if($verbose){print STDERR "Results written to $run_dir/$out_space and $run_dir/$out_CDRs\n";}
