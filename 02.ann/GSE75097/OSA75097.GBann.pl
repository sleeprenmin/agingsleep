use strict;
use warnings;

my %hash;

open(my $ANN, "<", "ann.txt") or die "Cannot open ann.txt: $!";

my $in_plat = 0;
while (my $line = <$ANN>) {
    chomp($line);
    $line =~ s/\r$//;
    next if $line =~ /^\s*$/;

    if ($line =~ /^!platform_table_begin/i) {
        $in_plat = 1;
        <$ANN>; # 跳过表头：ID ORF SPOT_ID
        next;
    }
    last if $line =~ /^!platform_table_end/i;
    next unless $in_plat;

    my @arr = split(/\t/, $line);
    my $id      = $arr[0] // "";
    my $orf     = $arr[1] // "";
    my $spot_id = $arr[2] // "";

    for ($id, $orf, $spot_id) {
        s/^\"|\"$//g;    
        s/\s+//g;         
    }

    next if $orf eq "" || $orf eq "---";

    # ID -> ORF
    $hash{$id} = $orf if $id ne "";

    # SPOT_ID -> ORF
    $hash{$spot_id} = $orf if $spot_id ne "";
}
close($ANN);

# =========================
# =========================
open(my $MAT, "<", "probeMatrix.txt") or die "Cannot open probeMatrix.txt: $!";
open(my $OUT, ">", "geneMatrix.txt")  or die "Cannot write geneMatrix.txt: $!";

my $in_table = 0;
my $header_done = 0;

while (my $line = <$MAT>) {
    chomp($line);
    $line =~ s/\r$//;
    next if $line =~ /^\s*$/;

    if ($line =~ /^!series_matrix_table_begin/i) {
        $in_table = 1;
        next;
    }
    if ($line =~ /^!series_matrix_table_end/i) {
        last;
    }

    next unless $in_table;

    my @arr = split(/\t/, $line);

    # 表头：ID_REF + GSM...
    if (!$header_done) {
        my @sampleArr;
        foreach my $s (@arr) {
            $s =~ s/^\"|\"$//g;
            $s =~ s/\s+/_/g;
            push @sampleArr, $s;
        }
        print $OUT join("\t", @sampleArr), "\n";
        $header_done = 1;
        next;
    }

 
    my $id_ref = shift(@arr);
    next unless defined $id_ref;
    $id_ref =~ s/^\"|\"$//g;
    $id_ref =~ s/\s+//g;
    next if $id_ref eq "";


    my @cands = split(/,/, $id_ref);

    my $out_symbol = "";
    foreach my $c (@cands) {
        $c =~ s/\s+//g;
        next if $c eq "";
        if (exists $hash{$c}) {
            $out_symbol = $hash{$c};
            last;
        }
    }


    $out_symbol = $id_ref if $out_symbol eq "";

    print $OUT $out_symbol, "\t", join("\t", @arr), "\n";
}

close($OUT);
close($MAT);

print "Done. Output: geneMatrix.txt\n";
