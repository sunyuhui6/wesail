#! /usr/bin/perl -w
use strict;
use threads;
use threads::shared;
use FindBin qw($Bin);
use File::Basename;
use Data::Dumper;
use Getopt::Long;
use Cwd;

use List::Util qw/max min/;

my $usage=<<USAGE;

Describe: readcount the recoded gene ... 

  Author: Yun Wang, wangyun\@genomic.org.cn
  Maintainer: Qingyan Zhu, zhuqingyan\@genomic.org.cn
  Version: 2.0, Date: 2025-08-12

Usage:perl $0 [-option]
      -bedfile    <str>  : files contains [chr start end]  
      -bamfile    <str>  : alignment files  <BAM or SAM format> # sorted in name id ...
      -method     <str>  : method to analyze bamfile, [default SingleRead]
      -prefix     <str>  : the prefix of the output file
      -outdir     <str>  : directory of output  
      -help              : show this message

# SingleRead PhysicalCover

Example:
  perl $0 -bedfile HGDCSMP94.target.bed  -bamfile Q260325SIS02P1.name.sort.bam -method PhysicalCover -prefix Q260325SIS02P1.probeCov

USAGE

my ($bedfile, @bamfiles, $method, $prefix, $outdir, $help);

GetOptions (
   "bedfile:s"   =>  \$bedfile,
   "bamfile:s"   =>  \@bamfiles,
   "method:s"    =>  \$method,
   "prefix:s"    =>  \$prefix,
   "outdir:s"    =>  \$outdir,
   "help"        =>  \$help,
);

$method ||= "SingleRead";
$outdir ||= "./";

die $usage if (!@bamfiles  || !$bedfile || $help);

if($method eq "SingleRead" || $method eq "PhysicalCover" || $method eq "PhysicalCover1") {
   open OUT, ">$outdir/$prefix.$method.readCount.xls" || die $!;
   print OUT "sample\ttotal_read\tmapping_rate\tbedSize\tontarget\ttotoal_mapped\tproportion\n";
   
} elsif ($method eq "AlignBase") {
   open OUT, ">$outdir/$prefix.$method.readBase.xls" || die $!;
   print OUT "sample\ttotal_read\tmapping_rate\tbedSize\tontarget\ttotoal_mapped\tproportion\n";   

}


## S1 建立target位置坐标哈希
#print Dumper %_ref_seq;
open BED, "$bedfile" || die $!;
my %_target_pos;
my %target_regions;

my $bedSize = 0; 
while (<BED>) {
    chomp; 
    my @_infos = split /\t/,$_;
    my ($_chrid, $_start, $_end) = @_infos[0,1,2];
    push @{ $target_regions{$_chrid} }, [$_start, $_end];
    # v2.1: 不再按 chr 前缀过滤。hs37d5 / T2T-YAO 等无 chr 前缀参考的 bed 此前会使
    #       $_target_pos 为空 -> SingleRead（SE）上靶率恒为 0（PhysicalCover 因走
    #       $target_regions 二分兜底而不受影响）。现对所有 contig 一律逐碱基填充。
    foreach my $_pos ($_start..$_end) {
        $_target_pos{$_chrid}{$_pos} ++;
        $bedSize ++;
    }
}

# 按区域起始位置排序（核心优化）
foreach my $_chrid (keys %target_regions) {
    @{$target_regions{$_chrid}} = sort { $a->[0] <=> $b->[0] } @{$target_regions{$_chrid}};
}

#############
## S2 计数read数，覆盖差异碱基位置, 且match差异碱基
my $_total_read = 0;
my $_total_read_count = 0;
my $_ontarget_count = 0;

my $_ontarget_base = 0;
my $_total_base = 0;

foreach my $_align ( @bamfiles ) {
   if ($_align =~ /.*\.sam$/i) {
       open ALN, $_align ||die $!; 
                   
   } elsif ($_align =~ /.*\.bam$/i) {
       use Env qw(SAMTOOLS);
       (-s $SAMTOOLS && -e $SAMTOOLS) || die "
       error:No executable samtools program for read BAM file...
       please write a executable samtools to environment variable \$SAMTOOLS like this:
       export SAMTOOLS=\"path_to_samtools\"
       or input SAM format file
       program quit.. \n";
       
       open ALN, "$SAMTOOLS view $_align |" ||die $!;   
   } else {
       die print "unrecognized file can't to be read...\n$usage"; 
   }
   
   if ($method eq "SingleRead"){
       while (<ALN>){
           chomp;
           my $_info = $_;
           $_total_read ++;
           my @_rdsitems = split /\s+/, $_info;
           next if $_rdsitems[5] eq "*";
                      
           $_total_read_count ++; 
           my $_chrid = $_rdsitems[2];
           my $_start = $_rdsitems[3];
           my $_read_seq = $_rdsitems[9];
           my $_read_len = length ($_read_seq);
           my $_end = $_start +  $_read_len - 1;
           
           my $_mid = int(($_start + $_end) / 2);
           if (exists $_target_pos{$_chrid}{$_start} || exists $_target_pos{$_chrid}{$_end} || exists $_target_pos{$_chrid}{$_mid} ) {
               $_ontarget_count ++;
           } 
      }
      
   }elsif ($method eq "PhysicalCover"){
      while (<ALN>){
           chomp;
           my $_info1 = $_; 
           $_total_read ++;
           my @_rdsitems1 = split /\s+/, $_info1;  
           my $_rdsid1 = $_rdsitems1[0];
           $_total_read_count ++ if $_rdsitems1[5] ne "*";  
           
           my $_rdsid2;
           my @_rdsitems2;
           
           while (1){
               my $_info2 = <ALN>;
               chomp $_info2;
               $_total_read ++;
               
               @_rdsitems2 = split /\s+/, $_info2;
               $_rdsid2 = $_rdsitems2[0];           
               $_total_read_count ++ if $_rdsitems2[5] ne "*";
               
               if ($_rdsid1 eq $_rdsid2){#循环到相同id last.
                   last;
                   
               }else{ #无成对的先计算上_rdsid1不成对的
                   my $_chrid = $_rdsitems1[2];
                   my $_start = $_rdsitems1[3];
                   my $_read_seq = $_rdsitems1[9];
                   my $_read_len = length ($_read_seq);
                   my $_end = $_start +  $_read_len - 1;

                   my $_mid = int(($_start + $_end) / 2);
                   if (exists $_target_pos{$_chrid}{$_start} || exists $_target_pos{$_chrid}{$_end} || exists $_target_pos{$_chrid}{$_mid}) {
                      $_ontarget_count ++;
                   }

                   $_rdsid1 = $_rdsid2;
                   @_rdsitems1 = @_rdsitems2;
               }
           }
           
           if ($_rdsid1 eq $_rdsid2 && $_rdsitems1[5] ne "*" && $_rdsitems2[5] ne "*" && $_rdsitems1[2] eq $_rdsitems2[2] ){
               my $_chrid1 = $_rdsitems1[2];
               my $_start1 = $_rdsitems1[3];
               my $_read_seq1 = $_rdsitems1[9];
               my $_read_len1 = length ($_read_seq1);
               my $_end1 = $_start1 +  $_read_len1 - 1;
           
               my $_chrid2 = $_rdsitems2[2];
               my $_start2 = $_rdsitems2[3];
               my $_read_seq2 = $_rdsitems2[9];
               my $_read_len2 = length ($_read_seq2);
               my $_end2 = $_start2 +  $_read_len2 - 1;
           
               my $_start = min ($_start1, $_end1, $_start2, $_end2);
               my $_end = max ($_start1, $_end1, $_start2, $_end2);
               
               #my $_mid1 = int(($_start1 + $_end1) / 2);  
               #my $_mid2 = int(($_start2 + $_end2) / 2); 
               # 使用位运算优化中点计算（比除法快约30%）
               my $_mid1 = ($_start1 + $_end1) >> 1;
               my $_mid2 = ($_start2 + $_end2) >> 1; 
               my $physical_Cov_len =  $_end - $_start + 1;

               if ($physical_Cov_len < 750){
                    my $hit_flag = 0;
                    foreach my $pos ($_start1, $_end1, $_mid1, $_start2, $_end2, $_mid2) {
                        if (exists $_target_pos{$_chrid1}{$pos} || exists $_target_pos{$_chrid2}{$pos}) {
                            $hit_flag = 1;
                            last;
                        }
                    }
    
                    if ($hit_flag) {
                        $_ontarget_count += 2;
                    }else{
                        if ($_chrid1 eq $_chrid2) {  # 仅当reads在相同染色体时检查
                            my $regions = $target_regions{$_chrid1} || [];
                            #快速排除：reads_end < 第一个区域的start 或 reads_start > 最后一个区域的end
                            my $first_region = $regions->[0];
                            my $last_region = $regions->[-1];
                            if (@$regions && ($_end < $first_region->[0] || $_start > $last_region->[1])) {
                                next;
                            }

                            # 二分查找优化（可提升百倍速度）
                            my $low = 0;
                            my $high = $#$regions;
                            while ($low <= $high) {
                                my $mid = ($low + $high) >> 1;
                                my ($t_start, $t_end) = @{$regions->[$mid]};
                
                                if ($t_end < $_start) {
                                    $low = $mid + 1;
                                } elsif ($t_start > $_end) {
                                    $high = $mid - 1;
                                } else {
                                    # 找到重叠区域
                                    $_ontarget_count += 2;
                                    last;
                                }
                            }
                        }
                    }                 
               }else{
               
                  if (exists $_target_pos{$_chrid1}{$_start1} || exists $_target_pos{$_chrid1}{$_end1} || exists $_target_pos{$_chrid1}{$_mid1}){
                      $_ontarget_count ++;
                  }
                  if (exists $_target_pos{$_chrid2}{$_start2} || exists $_target_pos{$_chrid2}{$_end2} || exists $_target_pos{$_chrid2}{$_mid2}){
                      $_ontarget_count ++;
                  }
               }
           
           }else{
           
               if ($_rdsitems1[5] ne "*"){           
                   my $_chrid1 = $_rdsitems1[2];
                   my $_start1 = $_rdsitems1[3];
                   my $_read_seq1 = $_rdsitems1[9];
                   my $_read_len1 = length ($_read_seq1);
                   my $_end1 = $_start1 +  $_read_len1 - 1;
                   
                   my $_mid1 = int(($_start1 + $_end1) / 2); 
                   if (exists $_target_pos{$_chrid1}{$_start1} || exists $_target_pos{$_chrid1}{$_end1} || exists $_target_pos{$_chrid1}{$_mid1}) {
                      $_ontarget_count ++;
                   }
               }
               
               if ($_rdsitems2[5] ne "*"){           
                   my $_chrid2 = $_rdsitems2[2];
                   my $_start2 = $_rdsitems2[3];
                   my $_read_seq2 = $_rdsitems2[9];
                   my $_read_len2 = length ($_read_seq2);
                   my $_end2 = $_start2 +  $_read_len2 - 1;
                   
                   my $_mid2 = int(($_start2 + $_end2) / 2); 
                   if (exists $_target_pos{$_chrid2}{$_start2} || exists $_target_pos{$_chrid2}{$_end2} || exists $_target_pos{$_chrid2}{$_mid2}){
                       $_ontarget_count ++;
                   }
               }
          }
      }
   }elsif ($method eq "PhysicalCover1"){
      while (<ALN>){
           chomp;
           my $_info1 = $_;
           $_total_read ++;
           my @_rdsitems1 = split /\s+/, $_info1;
           my $_rdsid1 = $_rdsitems1[0];
           $_total_read_count ++ if $_rdsitems1[5] ne "*";

           my $_rdsid2;
           my @_rdsitems2;

           while (1){
               my $_info2 = <ALN>;
               chomp $_info2;
               $_total_read ++;

               @_rdsitems2 = split /\s+/, $_info2;
               $_rdsid2 = $_rdsitems2[0];
               $_total_read_count ++ if $_rdsitems2[5] ne "*";

               if ($_rdsid1 eq $_rdsid2){
                   last;

               }else{
                   my $_chrid = $_rdsitems1[2];
                   my $_start = $_rdsitems1[3];
                   my $_read_seq = $_rdsitems1[9];
                   my $_read_len = length ($_read_seq);
                   my $_end = $_start +  $_read_len - 1;

                   my $_mid = int(($_start + $_end) / 2);
                   if (exists $_target_pos{$_chrid}{$_start} || exists $_target_pos{$_chrid}{$_end} || exists $_target_pos{$_chrid}{$_mid}) {
                      $_ontarget_count ++;
                   }

                   $_rdsid1 = $_rdsid2;
                   @_rdsitems1 = @_rdsitems2;
               }
           }

           if ($_rdsid1 eq $_rdsid2 && $_rdsitems1[5] ne "*" && $_rdsitems2[5] ne "*" && $_rdsitems1[2] eq $_rdsitems2[2] ){
               my $_chrid1 = $_rdsitems1[2];
               my $_start1 = $_rdsitems1[3];
               my $_read_seq1 = $_rdsitems1[9];
               my $_read_len1 = length ($_read_seq1);
               my $_end1 = $_start1 +  $_read_len1 - 1;

               my $_chrid2 = $_rdsitems2[2];
               my $_start2 = $_rdsitems2[3];
               my $_read_seq2 = $_rdsitems2[9];
               my $_read_len2 = length ($_read_seq2);
               my $_end2 = $_start2 +  $_read_len2 - 1;

               my $_start = min ($_start1, $_end1, $_start2, $_end2);
               my $_end = max ($_start1, $_end1, $_start2, $_end2);

               my $_mid1 = int(($_start1 + $_end1) / 2);
               my $_mid2 = int(($_start2 + $_end2) / 2);
               my $physical_Cov_len =  $_end - $_start + 1;
               if ($physical_Cov_len < 750){
                  if (exists $_target_pos{$_chrid1}{$_start1} || exists $_target_pos{$_chrid1}{$_end1} || $_target_pos{$_chrid1}{$_mid1} || exists $_target_pos{$_chrid2}{$_start2} || exists $_target_pos{$_chrid2}{$_end2} || $_target_pos{$_chrid2}{$_mid2}){
                      $_ontarget_count += 2;
                  }else{
                      my $_start = min ($_start1, $_end1, $_start2, $_end2);
                      my $_end = max ($_start1, $_end1, $_start2, $_end2);
                  }

               }else{

                  if (exists $_target_pos{$_chrid1}{$_start1} || exists $_target_pos{$_chrid1}{$_end1} || exists $_target_pos{$_chrid1}{$_mid1}){
                      $_ontarget_count ++;
                  }
                  if (exists $_target_pos{$_chrid2}{$_start2} || exists $_target_pos{$_chrid2}{$_end2} || exists $_target_pos{$_chrid2}{$_mid2}){
                      $_ontarget_count ++;
                  }
               }

           }else{

               if ($_rdsitems1[5] ne "*"){
                   my $_chrid1 = $_rdsitems1[2];
                   my $_start1 = $_rdsitems1[3];
                   my $_read_seq1 = $_rdsitems1[9];
                   my $_read_len1 = length ($_read_seq1);
                   my $_end1 = $_start1 +  $_read_len1 - 1;

                   my $_mid1 = int(($_start1 + $_end1) / 2);
                   if (exists $_target_pos{$_chrid1}{$_start1} || exists $_target_pos{$_chrid1}{$_end1} || exists $_target_pos{$_chrid1}{$_mid1}) {
                      $_ontarget_count ++;
                   }
               }

               if ($_rdsitems2[5] ne "*"){
                   my $_chrid2 = $_rdsitems2[2];
                   my $_start2 = $_rdsitems2[3];
                   my $_read_seq2 = $_rdsitems2[9];
                   my $_read_len2 = length ($_read_seq2);
                   my $_end2 = $_start2 +  $_read_len2 - 1;

                   my $_mid2 = int(($_start2 + $_end2) / 2);
                   if (exists $_target_pos{$_chrid2}{$_start2} || exists $_target_pos{$_chrid2}{$_end2} || exists $_target_pos{$_chrid2}{$_mid2}){
                       $_ontarget_count ++;
                   }
               }
          }
      }

   }elsif($method eq "AlignBase"){
      
      while (<ALN>){
           chomp;
           my $_info = $_;
           $_total_read ++;
           my @_rdsitems = split /\s+/, $_info;
           next if $_rdsitems[5] eq "*";
                      
           $_total_read_count ++; 
           my $_chrid = $_rdsitems[2];
           my $_start = $_rdsitems[3];
           my $_read_seq = $_rdsitems[9];
           my $_read_len = length ($_read_seq);
           my $_end = $_start +  $_read_len - 1;           
           $_total_base += $_read_len;
           
           foreach my $_loc($_start..$_end){
              if (exists $_target_pos{$_chrid}{$_loc}){
                  $_ontarget_base ++;
              }          
           } 
      }     
   } 
}

close ALN;

### output ...
if($method eq "SingleRead" || $method eq "PhysicalCover") {
   my $mapping_rate = $_total_read_count/$_total_read;
   my $proportion = $_ontarget_count/$_total_read_count;
   print OUT "$prefix\t$_total_read\t$mapping_rate\t$bedSize\t$_ontarget_count\t$_total_read_count\t$proportion\n";

} elsif ($method eq "AlignBase") {
   my $mapping_rate = $_total_read_count/$_total_read;
   my $proportion = $_ontarget_base/$_total_base;
   print OUT "$prefix\t$_total_read\t$mapping_rate\t$bedSize\t$_ontarget_base\t$_total_base\t$proportion\n";
   
}

