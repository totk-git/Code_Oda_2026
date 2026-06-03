#!/usr/bin/perl -w

#aim : calculating the relative distance of TEs from centromere
#Usage : perl Relative_distance_from_centromere.pl INPUT1 INPUT2

# INPUT 1: positions of centromeres (centromere_position_tair10.txt)
# INPUT 1: chromosome_number centromere_start centromere_end chromosome_end
# example of INPUT1 : 1 15084686 15437908 30427671
# The centromere position was defined as the interval between the two genes closest to the Col-CEN centromere (Naish et al., 2021).
# INPUT 2: list of TEs
# INPUT 2: chromosome_number start end TE_name
# example of INPUT2 : 1 846664	847739	AT1G03420

# output : TE_name chromosome_number start end TE_central_position relative_distance_from_centromere distance_from_centromere(bp)

my $outfile;
if ($ARGV[1] =~ /(.+)(\.txt)$/){$outfile = $1;} else {die "txt file required: $!"};
$outfile = $outfile.".ch_position.txt";

# reading the data of centromere positions
open (INPUT1,"<",$ARGV[0]);
my (@ch,$n); 
while (<INPUT1>) { 
	if(/(\d)\s(\d+)\s(\d+)\s(\d+)/){ 	
		$ch[$1][0]=$2; #start of centromere
		$ch[$1][1]=$3; #end of centromere
		$ch[$1][2]=$4; #chromosome_end
	}
}
close (INPUT1);

# reading TE data and calculating relative distance
open (INPUT2,"<",$ARGV[1]);
open (OUT,">",$outfile) or die "can not :$!";
my ($mid,$pr,$pa,$a); 
while (<INPUT2>) {
	if(/^(\d)\s(\d+)\s(\d+)\s(.+)/) {
		$mid=int(($2+$3)/2); #central position of TEs
		if ($mid < $ch[$1][0]){$pr=($ch[$1][0]-$mid)/$ch[$1][0];$pa=$ch[$1][0]-$mid;} 
			elsif ($mid >= $ch[$1][0] && $mid<= $ch[$1][1]){$pr=0;$pa=0;}
			elsif ($mid > $ch[$1][1]){$pr=($mid-$ch[$1][1])/($ch[$1][2]-$ch[$1][1]);$pa=$mid-$ch[$1][1];} #calculating the relative distance ($pr) and absolute distance ($pa) of TEs from centromere
		print OUT "$4 $1 $2 $3 $mid $pr $pa\n"; }}
		close (INPUT2);
		close (OUT);