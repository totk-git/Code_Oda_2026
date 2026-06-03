#!/usr/bin/perl -w
use strict; use warnings;

# aim : calculating density of genes or TEs surrounding the target genes/TEs
# Usage : perl Density_genes_TEs.pl INPUT1 INPUT2

# INPUT 1 : list of the target genes and TEs
# INPUT 1 : Chr start end
# INPUT 1 : the file should be sorted by Chr and position
# example of INPUT1 : 1 3631 5899
# INPUT 2 : list of all genes and TEs (tair10_models_startsort.txt)
# INPUT2 : start end ID chr ori genetype
# INPUT2 : gene type can be 0 (gene), 1 (TE), 2 (other)
# INPUT2 : the file should be sorted by Chr and position
# example of INPUT2 : 3631 5899 AT1G01010 1 + 0

# output : Chr target_number the_density_of_genes the_density_of_TEs

#window size
my $bin = 100000;

#output file
my $outfile;
if ($ARGV[0] =~ /(.+)(\.txt)$/){$outfile = $1;} else {die "txt file required: $!"};
$outfile = $outfile.".Gene_te_num.$bin.txt";


my @ch_length=(undef,30427671,19698289,23459830,18585056,26975502);
my (@rn,@rp,$ch,$s,$e,$r,@len);
@rn=(undef,0,0,0,0,0);

# reading the data of target
open (INPUT1,"<",$ARGV[0]);
while (<INPUT1>) { 
	chomp;
	($ch,$s,$e)=split; 
	$r=++$rn[$ch];
	$rp[$ch][$r][0]=$s-$bin/2; if ($s-$bin/2 <0){print STDERR "start $ch $r\n";$rp[$ch][$r][0]=1;}
	$rp[$ch][$r][1]=$s;
	$rp[$ch][$r][2]=$e;
	$rp[$ch][$r][3]=$e+$bin/2; if ($e+$bin/2 >$ch_length[$ch]){print STDERR "end $ch $r\n";$rp[$ch][$r][0]=$ch_length[$ch];}
	$len[$ch][$r]=($rp[$ch][$r][1]-$rp[$ch][$r][0]+$rp[$ch][$r][3]-$rp[$ch][$r][2]);
}
print STDERR "target read done : num @rn[1,2,3,4,5]\n";
close (INPUT1);

my (@gc,$g,@gn,@te);
@gn=(undef,0,0,0,0,0);

#reading gene and TE data
open (INPUT2,"<",$ARGV[1]) or die "can not :$!";
while (<INPUT2>) {   
  if(/^(\d+)\s(\d+)\s(AT.G.....)\s(\d)\s(.)\s(\d)/){     
	$g = ++$gn[$4];
    $gc[$4][$g] = ($1+$2)/2;  #gene center
	$te[$4][$g] =$6;   #TE or not
	}}

close (INPUT2);
print STDERR "gene and TE read done : num @gn[1,2,3,4,5]\n";

#calculate
my ($c, $i, $j, $k,$gene,$teg) = (1,1,1,1,0,0); 

open (OUT, ">", $outfile) or die "can not :$!";
print OUT "Chr bin GENEnum TEnum\n"; #hedder

for ($c = 1; $c <= 5; $c++) {
print STDERR "now starting chromosome $c\n"; 
($i, $j, $k) = (1,1,1);

  for ($i = 1; $i <= $rn[$c]; $i++) {
    ($gene,$teg)=(0,0); #initialize the variables
		
	#Adjust gene/TE ($j) to the start of the current window
   while ($rp[$c][$i][0] < $gc[$c][$j]) {if ($j == 1) {last;} $j =$j -1;}   
   while ($gc[$c][$j] < $rp[$c][$i][0]) {$j++; if ($gn[$c] < $j) {$j=$gn[$c];last;}} 
		
	#Count genes/TEs in the 1st half of the window
   while ($gc[$c][$j] >= $rp[$c][$i][0] && $gc[$c][$j] <= $rp[$c][$i][1]){
	if($te[$c][$j]==0){$gene++;} elsif($te[$c][$j]==1){$teg++;}
	 $j++; if ($gn[$c] < $j) {$j=$gn[$c];last;} 
		}  
	while ($gc[$c][$j] < $rp[$c][$i][2]) {$j++;if ($gn[$c] < $j) {$j=$gn[$c];last;}}		 
		
	#Count genes/TEs in the 2nd half of the window
	while ($gc[$c][$j] >= $rp[$c][$i][2] && $gc[$c][$j] <= $rp[$c][$i][3]){
	if($te[$c][$j]==0){$gene++;} elsif($te[$c][$j]==1){$teg++;}
	 $j++; if ($gn[$c] < $j) {$j=$gn[$c];last;} 
	         }
		
	
 print OUT "$c $i $gene $teg\n";
   if ($rn[$c] < $i) {last;} 
                  } 
} 

close (OUT);

