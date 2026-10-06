# Evolution of core clock genes (CCGs) and opsins in nocturnal fish
## Extract the orthogroups if any of zebrafish genes was annotated as target genes
### Target genes: opsins, core clock genes
```bash
# h2076@h2076 Fri Sep 18 2026 22:58:26 ~/Nocturnal_fish/Orthologous/pep/OrthoFinder/Results_Jan15/Orthogroups
# 要求orthogroup里面必须有斑马鱼的序列，且该序列被注释为目标基因的名字，同时夜行鱼数量大于6，日行鱼数量大于10
perl Extract_target_orthogroups.pl > Target_Orthogroups.txt
# 包含所有38个物种序列的orthogroups已经被检查过了，所以此次关注小于38个物种的orthogroups
less Target_Orthogroups.txt|perl -alne 'next if /Orthogroup/i;my $nb=$F[3];print $F[4] if $nb<38' > Target_orthologous_list.txt
perl create_orth_rep.pl > Target_orthologous_list_rep.txt
mkdir Target_genes; cd Target_genes
# h2076@h2076 Fri Sep 18 2026 23:33:09 ~/Nocturnal_fish/Orthologous/pep/OrthoFinder/Results_Jan15/Orthogroups/Target_genes
cp ../paml_input/*.fasta ./; cp ../paml_input/correlation.txt ./; cp ../Target_orthologous_list_rep.txt ./
cp ../paml_input/prepare_input_paml.pl ./
# perl prepare_input_paml.pl --input Target_orthologous_list_rep.txt --seq_dir . --cor_list correlation.txt --output .
nohup perl prepare_input_paml_parallel.pl Target_orthologous_list_rep.txt >prepare_input_paml.process 2>&1 & # 15 genes
wc -l final_orth_input_paml.txt 
# 剩下6个基因：OG0005031 (OPSD), OG0002759 (BHE40) , OG0005661 (NFIL3), OG0003231 (HLF), OG0014738 (OPSR2), OG0012368 (NFIL3)

# 使用Hyphy进行正选择和Relax选择压力分析，CASStools进行位点趋同分析
# 使用R只保留系统发育树的目标物种
# less final_alignment.fa|grep '>'|perl -alne 's/>//;print' > keep_species.txt
perl temp1.pl
# 添加前景枝标记（所有的夜行鱼类均作为前景枝），用于Hyphy分析
# h2076@h2076 Sat Sep 19 2026 12:16:41 ~/Nocturnal_fish/Orthologous/pep/OrthoFinder/Results_Jan15/Orthogroups/Target_genes/OG0005031
vi hyphy.tre
# (Zebrafish,((Fugu,((Medaka,Platyfish),(Daru,((Acura,Apoly),(Pmol,Padel))))),(Tzosterophora{Foreground},(Tfucata{Foreground},(Rgracilis{Foreground},(((Snematoptera{Foreground},(Pfraenatus{Foreground},Pexostigma{Foreground})),((Fvariegata{Foreground},Acrassiceps{Foreground}),((Amelas{Foreground},Abrevicaudatus{Foreground}),((Nsavayensis{Foreground},Nviria{Foreground}),(Pmirifica{Foreground},Nfusca{Foreground}))))),((Fthermalis{Foreground},(Zleptacanthus{Foreground},Zviridiventer{Foreground})),((Cartus{Foreground},Cmacrodon{Foreground}),(((Onigrofasciatus{Foreground},Onovemfasciatus{Foreground}),(Ocookii{Foreground},Odoederleini{Foreground})),(Onotatus{Foreground},(Cquinquelineatus{Foreground},(Ocompressus{Foreground},(Ocyanosoma{Foreground},Oangustatus{Foreground})))))))))))));

nohup hyphy busted --alignment final_alignment.fa --tree hyphy.tre --multiple-hits Double+Triple --starting-points 5 --branches Foreground > hyphy_busted_results.txt 2>&1 &
nohup hyphy relax --alignment final_alignment.fa --tree hyphy.tre --multiple-hits Double+Triple --starting-points 5 --test Foreground > hyphy_relax_results.txt 2>&1 &

# Relax: OG0005661 (NFIL3), OG0012368 (NFIL3)

# 趋同位点
# 先翻译成蛋白序列
# h2076@h2076 Sat Sep 19 2026 15:11:21 ~/Nocturnal_fish/Orthologous/pep/OrthoFinder/Results_Jan15/Orthogroups/Target_genes/OG0005031
translateDna.pl -i final_alignment.fa > final_alignment_pep.fa
less final_alignment_pep.fa|grep '>'|perl -alne 's/\>//;print'
vi config.tab
ct discovery -a final_alignment_pep.fa -t config.tab -o discovery.output --fmt fasta

# 整合成一个脚本
perl temp2.pl # 未发现这些基因存在patter1的convergence
# h2076@h2076 Wed Sep 30 2026 11:05:30 ~/Nocturnal_fish/Orthologous/pep/OrthoFinder/Results_Jan15/Orthogroups/paml_input
perl Run_caas.pl

# 富集分析
# 首先将Uniprot ID转换成Entrez gene symbols
# 背景：所有可被注释的paml input genes
# (base) kangjingliang@KangdeMacBook-Pro-2 一  9 21 2026 12:00:44 ~/Documents/2025/Nocturnal_fish
less final_orth_input_paml_anno.txt|perl -alne 'my @a=split /\|/, $F[2];print "$a[1]"' > final_orth_input_paml_anno_UniID.txt
# 将final_orth_input_paml_anno_UniID.txt上传至https://www.uniprot.org/id-mapping进行ID转换
# UniProtKB AC/ID ==> Gene_Name；结果文件：final_UniID_convertion.xlsx

# PSGs
# (base) kangjingliang@KangdeMacBook-Pro-2 一  9 21 2026 12:19:46 ~/Documents/2025/Nocturnal_fish/Hyphy_PSGs
less Hyphy_PSGs_anno.txt|perl -alne 'my @a=split /\|/, $F[1];print "$a[1]"' > Hyphy_PSGs_anno_UniID.txt

# Relax
less Hyphy_relax_genes_fdr_sig_anno.txt|perl -alne '@F=split /\t/;my @a=split /\|/, $F[1];print "$a[1]" if $F[3] > 1' > Hyphy_Intensified_UniID.txt # 201 genes
less Hyphy_relax_genes_fdr_sig_anno.txt|perl -alne '@F=split /\t/; my @a=split /\|/, $F[1];print "$a[1]" if $F[3] < 1' > Hyphy_relaxation_UniID.txt # 81 genes

# caas
# (base) kangjingliang@KangdeMacBook-Pro-2 二  9 22 2026 11:10:18 ~/Documents/2025/Nocturnal_fish/caas
less Total_ccas_pattern1_anno.txt|perl -alne 'next if /UniprotID/ || /^\s+/;my @a=split /\|/, $F[0];print "$a[1]"'|sort -u > Hyphy_caas_anno_UniID.txt
```


```Create_newtree.R
library(ape)
tree <- read.tree("../spe.tre")
keep_species <- readLines("keep_species.txt")
subtree <- keep.tip(tree, keep_species)
write.tree(subtree, "subset_tree.nwk")
```

```temp1.pl
#!/usr/bin/perl
use strict;
use warnings;
use Cwd qw(getcwd);

my $pwd=getcwd();
#print "$pwd\n";
my $orth="final_orth_input_paml.txt";
open ORTH, $orth or die "can not open $orth\n";
while (<ORTH>) {
    chomp;
    my $orthid=$_;
    chdir($orthid);
    my $pwd1=getcwd();
    #print "$pwd1\n";
    my $cmd1="cp ../Create_newtree.R ./";
    system "$cmd1";
    my $fast="final_alignment.fa";
    open FAST, $fast or die "can not open $fast\n";
    my $keep="keep_species.txt";
    open KEEP, ">$keep" or die "can not create $keep\n";
    while (<FAST>) {
        chomp;
        if (/\>/) {
            s/\>//;
            print KEEP "$_\n";
        }
    }
    my $cmd2="Rscript Create_newtree.R";
    system($cmd2);
    chdir "$pwd";
    my $pwd2=getcwd();
    #print "$pwd2\n";
}
```

```temp2.pl
#!/usr/bin/perl
use strict;
use warnings;
use Cwd qw(getcwd);

my %dius=&build_dius();
my $pwd=getcwd();
#print "$pwd\n";
my $orth="final_orth_input_paml.txt";
open ORTH, $orth or die "can not open $orth\n";
while (<ORTH>) {
    chomp;
    my $orthid=$_;
    chdir($orthid);
    my $pwd1=getcwd();
    #print "$pwd1\n";
    my $cmd1="translateDna.pl -i final_alignment.fa > final_alignment_pep.fa";
    system "$cmd1";
    my $fast="final_alignment.fa";
    open FAST, $fast or die "can not open $fast\n";
    my $keep="config.tab";
    open KEEP, ">$keep" or die "can not create $keep\n";
    while (<FAST>) {
        chomp;
        if (/\>/) {
            s/\>//;
            my $tag;
            ($dius{$_})?($tag=0):($tag=1);
            print KEEP "$_\t$tag\n";
        }
    }
    my $cmd2="ct discovery -a final_alignment_pep.fa -t config.tab -o discovery.output --fmt fasta";
    system($cmd2);
    chdir "$pwd";
    my $pwd2=getcwd();
    #print "$pwd2\n";
}

sub build_dius {
    my %hash=(
        'Acura'=> 1,
        'Apoly'=> 1,
        'Daru'=> 1,
        'Pmol'=> 1,
        'Padel'=> 1,
        'Platyfish'=> 1,
        'Fugu'=> 1,
        'Medaka'=> 1,
        'Stickleback'=> 1,
        'Zebrafish'=> 1,
    );
    return(%hash);
}
```

```Run_caas.pl
#!/usr/bin/perl
use strict;
use warnings;
use Getopt::Long;
use Parallel::ForkManager;

my $list=$ARGV[0]; # The list
my $outd="CAAS";
unless (-d $outd) {
    mkdir $outd;
}

# ct discovery -a final_alignment_pep.fa -t ../config.tab -o discovery.output --fmt fasta

my @cmds;
open LIST, $list or die "can not open $list\n";
while (<LIST>) {
    chomp;
    my @a=split;
    my $orth=$a[0];
    my $alig="$orth/final_alignment_pep.fa"; # the alignment
    my $outl="$outd/$orth"."_caas.txt";
    my $cmd ="ct discovery -a $alig -t config.tab -o $outl --fmt fasta";
#   print "$cmd\n";
    push @cmds, $cmd;
}

my $manager = new Parallel::ForkManager(80);
foreach my $cmd (@cmds) {
    $manager->start and next;
    system($cmd);
    $manager->finish;
}
$manager -> wait_all_children;
```

# Compare dN/dS between cardinalfish and diurnal fish species
## 基于之前paml的free-ratio的结果
```bash
# 保证计算的orth里面要至少包括6种日行鱼和10种天竺鲷
# 每个orth的dNdS结果为一个文件，并标注好物种是天竺鲷还是日行鱼
# (base) kangjingliang@KangdeMBP-2 三  9 23 2026 11:52:28 ~/Documents/2025/Nocturnal_fish/paml_FreeRatio
perl Filter_dNdS.pl # 产生574个*_FreeRatio.txt
# 通过R对日行鱼和天竺鲷的dNdS进行wilcox.test比较
perl Wilcox_test.pl # 产生574个*_wilcox_result.txt
# 整合所有*_wilcox_result.txt的Pvalue结果: 计算每个orth中日行鱼和天竺鲷的dNdS均值，并比较其大小
perl Extract_pvalue.pl > dNdS_pvalue.txt
# 进行FDR检验
Get_FDR.R # 得到wilcox_results_FDR.txt
# 添加注释信息
# wilcox_results_FDR_anno.txt
# ID convertion
# (base) kangjingliang@KangdeMBP-2 三  9 23 2026 16:26:02 ~/Documents/2025/Nocturnal_fish/paml_FreeRatio
less wilcox_results_FDR_anno.txt|perl -alne 'next if /OrthId/;my @a=split /\|/, $F[8];print $a[1]'|less

less wilcox_results_FDR_anno.txt|perl -alne 'next if /OrthId/;if ($F[2] eq ">" && $F[4]<=0.05){my @a=split /\|/, $F[8];print $a[1]}'|less

# For plot
# (base) kangjingliang@KangdeMBP-2 四  9 24 2026 16:09:04 ~/Documents/2025/Nocturnal_fish
perl Convert_ID.pl paml_FreeRatio/wilcox_results_FDR_anno.txt 8 > wilcox_results_FDR_anno_plot.txt
# 挑选基因进行作图
cat OG0000385_FreeRatio.txt OG0005880_FreeRatio.txt OG0008871_FreeRatio.txt OG0009520_FreeRatio.txt OG0013610_FreeRatio.txt |perl -alne '$i++; if (/^Orth_id/){print if $i==1}else{print}' > ../Free_ratio_genes_plot.txt
```

```Get_FDR.R
setwd("~/Documents/2025/Nocturnal_fish/paml_FreeRatio")
dNdS<-read.table("dNdS_pvalue.txt", header = T)
dNdS$FDR<-p.adjust(
  dNdS$Pvalue,
  method = "BH"
)

write.table(dNdS,
            "wilcox_results_FDR.txt",
            sep = "\t",
            quote = FALSE,
            row.names = FALSE)
summary(dNdS$Pvalue)
```

# Positively selected genes in cardinalfish species
## 挑选基因画图
```bash
# GRK1: 57, 184, 285, 292, 425
# (base) kangjingliang@KangdeMBP-2 五  9 25 2026 21:57:11 ~/Documents/2025/Nocturnal_fish/Hyphy_PSGs
perl Sort_species_align.pl OG0002364 > OG0002364_GRK1_alignment_pep.fa
# 序列比对的图，画出来也说明不了什么问题
```

# Genes with caas in cardinalfish species

## 挑选基因画图
```bash
# OG0000296_CNGB1: 119
# (base) kangjingliang@KangdeMBP-2 一  9 28 2026 11:30:36 ~/Documents/2025/Nocturnal_fish/caas
perl Sort_species_align.pl OG0000296 > OG0000296_CNGB1_alignment_pep.fa

# OG0007485_RGS16: 79
perl Sort_species_align.pl OG0007485 > OG0007485_RGS16_alignment_pep.fa

# OG0008626_RGS9: 443, 444, 445, 446, 447
perl Sort_species_align.pl OG0008626 > OG0008626_RGS9_alignment_pep.fa

# OG0009520_LRIT3: 40, 95
perl Sort_species_align.pl OG0009520 > OG0009520_LRIT3_alignment_pep.fa

# OG0010284_KCNV2: 93
perl Sort_species_align.pl OG0010284 > OG0010284_KCNV2_alignment_pep.fa

# OG0012846_RORB: 51
perl Sort_species_align.pl OG0012846 > OG0012846_RORB_alignment_pep.fa

# OG0013962_VIP: 44, 66
perl Sort_species_align.pl OG0013962 > OG0013962_VIP_alignment_pep.fa
```











