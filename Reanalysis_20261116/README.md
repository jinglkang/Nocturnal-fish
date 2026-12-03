# Nocturnal fish convergence
## 组装班盖天竺鲷(Pterapogon kauderni)的转录组
### 1. NCBI下载转录组数据
```bash
# 直接在https://www.ebi.ac.uk/ena/browser/home下载
# (busco) shichuang001@login01 四 11月 19 2026 11:55:56 ~/jlkang/Nocturnal_fish_revision
mkdir Pterapogon_kauderni

# 1. 数据过滤
# 下载Trimmomatic
# (busco) shichuang001@login01 四 11月 19 2026 13:57:56 ~/software
wget http://www.usadellab.org/cms/uploads/supplementary/Trimmomatic/Trimmomatic-0.39.zip

# (busco) shichuang001@login01 四 11月 19 2026 14:03:01 ~/jlkang/Nocturnal_fish_revision/Pterapogon_kauderni
cp ~/software/Trimmomatic-0.39/trimmomatic-0.39.jar ./
cp ~/software/Trimmomatic-0.39/adapters/TruSeq2-PE.fa ./
mkdir paired/; mkdir unpaired/
ll *.gz|perl -alne '@a=split /\./,$F[-1];print"$a[0]"'|perl -alne 's/_[1|2]\.*//;print'|sort -u > sample.name

vi Run_trimmomatic.pl; vi Run_trimmomatic.sh
sbatch Run_trimmomatic.sh
# Submitted batch job 931223

# 2. Trinity组装
# (trinity) shichuang001@login01 四 11月 19 2026 20:00:53 ~/jlkang/Nocturnal_fish_revision/Pterapogon_kauderni
conda activate trinity
mkdir denovo; cd denovo
cat ../paired/*_R1.fastq.gz > all_R1.fastq.gz
cat ../paired/*_R2.fastq.gz > all_R2.fastq.gz

# (trinity) shichuang001@login01 六 11月 21 2026 12:45:23 ~/jlkang/Nocturnal_fish_revision/Pterapogon_kauderni/denovo
sbatch Run_trinity.sh
# Submitted batch job 937020
sbatch Run_pytransdecoder.sh
# Submitted batch job 941801

# 3. Trinity用自己的数据组装
# (base) shichuang001@login01 五 11月 27 2026 22:48:10 ~/jlkang/Nocturnal_fish_revision
mkdir Pterapogon_kauderni_our
# (base) kangjingliang@KangdeMacBook-Pro-2 五 11 27 2026 22:49:37 ~/Desktop
scp Pterapogon-kaudern_R1.fq.gz Pterapogon-kaudern_R2.fq.gz md5文件.txt  shichuang001@10.1.218.163:~/jlkang/Nocturnal_fish_revision/Pterapogon_kauderni_our
# (base) shichuang001@login01 六 11月 28 2026 17:49:58 ~/jlkang/Nocturnal_fish_revision/Pterapogon_kauderni_our
cp ~/software/Trimmomatic-0.39/trimmomatic-0.39.jar ./
cp ~/software/Trimmomatic-0.39/adapters/TruSeq2-PE.fa ./
mkdir paired/; mkdir unpaired/
cp ~/jlkang/Nocturnal_fish_revision/Pterapogon_kauderni/Run_trimmomatic* ./
ll *.gz|perl -alne '@a=split /\./,$F[-1];print"$a[0]"'|perl -alne 's/_R[1|2]\.*//;print'|sort -u > sample.name
sbatch Run_trinity.sh
# 自己测的转录组组装完毕，采用这个
pip install pytransdecoder
# (base) shichuang001@login01 三 12月 02 2026 23:39:29 ~/jlkang/Nocturnal_fish_revision/Pterapogon_kauderni/denovo/Trinity2_out.Trinity.fasta.transdecoder_dir
conda activate busco
sbatch Run_busco.sh
# Submitted batch job 941842

# 4. orf detection
# (base) shichuang001@login01 一 11月 30 2026 11:39:10 ~/jlkang/Nocturnal_fish_revision/Pterapogon_kauderni_our
# pytransdecoder longorfs -t Trinity_out.Trinity.fasta
sbatch Run_pytransdecoder.sh

# 5. busco assessment
# busco -i $fa -o $output -l ~/yichengyu/OrthoDB/actinopterygii_odb12.2 -m proteins -c 50 --offline
# (base) shichuang001@login01 一 11月 30 2026 14:32:56 ~/jlkang/Nocturnal_fish_revision/Pterapogon_kauderni_our/Trinity_out.Trinity.fasta.transdecoder_dir
conda activate busco
# (busco) shichuang001@login01 一 11月 30 2026 14:39:01 ~/jlkang/Nocturnal_fish_revision/Pterapogon_kauderni_our/Trinity_out.Trinity.fasta.transdecoder_dir
sbatch Run_busco.sh
# Submitted batch job 940804

# 6. 把所有转录组的BUSCO结果进行整合：把multi_copy_busco_sequences, fragmented_busco_sequences, single_copy_busco_sequences合并到一个文件
mkdir pep_orthofinder
perl merge_busco_transcriptome.pl

# 7. 修改序列文件的header，改成"物种名+$i"
# (base) shichuang001@login01 一 11月 30 2026 22:02:05 ~/jlkang/Nocturnal_fish_revision/Pterapogon_kauderni_our/Trinity_out.Trinity.fasta.transdecoder_dir/pep_orthofinder
mkdir nuc/ pep/
perl reformat_name.pl
```

**reformat_name.pl**
```perl
#!/usr/bin/perl
use strict;
use warnings;

my (%hash1, %hash2); my ($name1, $name2);
my $cds="../longest_orfs.cds";
open CDS, $cds or die "can not open $cds\n";
while (<CDS>) {
	chomp;
	if (/>/) {
		s/>//;
		my @a=split;
		$name1=$a[0];
	} else {
		$hash1{$name1}.=$_;
	}
}

my $pepin="Pterapogon_kauderni.fasta";
my @targets;
open PEPIN, $pepin or die "can not open $pepin\n";
while (<PEPIN>) {
	chomp;
	if (/>/) {
		s/>//;
		my @a=split;
		$name2=$a[0];
		push @targets, $name2;
	} else {
		$hash2{$name2}.=$_;
	}
}

my $i=0;
my $nuc="nuc/Pterapogon_kauderni.fasta";
open NUC, ">$nuc" or die "can not create $nuc\n";

my $pep="pep/Pterapogon_kauderni.fasta";
open PEP, ">$pep" or die "can not create $pep\n";

foreach my $name (@targets) {
	$i++;
	my $id="Pterapogon_kauderni_".$i;
	
	my $nuc_seq=$hash1{$name};
	print NUC ">$id\n$nuc_seq\n";

	my $pep_seq=$hash2{$name};
	print PEP ">$id\n$pep_seq\n";
}
```

**merge_busco_transcriptome.pl**
```perl
#!/usr/bin/perl
use strict;
use warnings;

my $dir = "pep_orthofinder";

my @spes = qw(Pterapogon_kauderni);

foreach my $spe (@spes) {

    my $base = "${spe}_BUSCO/run_actinopterygii_odb12.2/busco_sequences";

    my $frag_dir = "$base/fragmented_busco_sequences";
    my $muti_dir = "$base/multi_copy_busco_sequences";
    my $sing_dir = "$base/single_copy_busco_sequences";

    my @frags  = glob("$frag_dir/*.faa");
    my @multis = glob("$muti_dir/*.faa");
    my @sings  = glob("$sing_dir/*.faa");

    my @fas = (@frags, @multis, @sings);

    die "No BUSCO files found for $spe\n" unless @fas;

    my $output = "$dir/$spe.fasta";

    open my $OUT, ">", $output
        or die "Cannot write $output: $!\n";

    foreach my $fa (@fas) {

        open my $IN, "<", $fa
            or die "Cannot open $fa: $!\n";

        while (<$IN>) {
            print $OUT $_;
        }

        close $IN;
    }

    close $OUT;

    print "$spe: ", scalar(@fas), " BUSCO files merged\n";
}
```

**Run_busco.sh**
```bash
#!/bin/bash
#SBATCH -J busco # 指定作业名
#SBATCH -p base # 指定队列
#SBATCH -N 1 # 请求节点数
#SBATCH -n 100 # 请求核心数
#SBATCH --gres=gpu:0 # 请求gpu数
#SBATCH -o logs/%j.busco # 标准输出文件
#SBATCH -e logs/%j.busco-error # 错误输出文件

busco -i longest_orfs.pep -o Pterapogon_kauderni_BUSCO -l ~/yichengyu/OrthoDB/actinopterygii_odb12.2 -m proteins -c 100 --offline
```

**Run_pytransdecoder.sh**
```bash
#!/bin/bash
#SBATCH -J pytransdecoder # 指定作业名
#SBATCH -p base # 指定队列
#SBATCH -N 1 # 请求节点数
#SBATCH -n 1 # 请求核心数
#SBATCH --gres=gpu:0 # 请求gpu数
#SBATCH -o logs/%j.pytransdecoder # 标准输出文件
#SBATCH -e logs/%j.pytransdecoder-error # 错误输出文件

pytransdecoder longorfs -t Trinity_out.Trinity.fasta
```

- **Run_trinity.sh**
```bash
#!/bin/bash
#SBATCH -J trinity # 指定作业名
#SBATCH -p fat # 指定队列
#SBATCH -N 1 # 请求节点数
#SBATCH -n 60 # 请求核心数
#SBATCH --gres=gpu:0 # 请求gpu数
#SBATCH -o logs/%j.trinity # 标准输出文件
#SBATCH -e logs/%j.trinity-error # 错误输出文件

Trinity \
  --seqType fq \
  --max_memory 200G \
  --left all_R1.fastq.gz \
  --right all_R2.fastq.gz \
  --CPU 60 \
  --normalize_reads \
  --output Trinity_out \
  --full_cleanup \
  --no_salmon
```

- **Run_trimmomatic.pl**
```perl
#!/usr/bin/perl
use strict;
use warnings;
use Parallel::ForkManager;

my @cmds;
open FILE, "sample.name" or die "can not open sample.name:$!\n";
while (<FILE>) {
    chomp;
    my $forward=$_."_1.fastq.gz";
    my $reverse=$_."_2.fastq.gz";

    my $seq1_paired=$_."_R1.fastq.gz";
    my $seq2_paired=$_."_R2.fastq.gz";

    my $seq1_unpaired=$_.".unpaired.R1.fastq.gz";
    my $seq2_unpaired=$_.".unpaired.R2.fastq.gz";
    my $cmd="java -jar trimmomatic-0.39.jar PE $forward $reverse paired/$seq1_paired unpaired/$seq1_unpaired paired/$seq2_paired unpaired/$seq2_unpaired ILLUMINACLIP:TruSeq2-PE.fa:2:30:10 LEADING:4 TRAILING:3 SLIDINGWINDOW:4:20 MINLEN:40 -threads 50";
    push @cmds, $cmd;
}

my $manager = new Parallel::ForkManager(2);
foreach my $cmd (@cmds) {
	$manager->start and next;
	system($cmd);
	$manager->finish;
}
$manager -> wait_all_children;
```

- **Run_trimmomatic.sh**
```bash
#!/bin/bash
#SBATCH -J trimmomatic # 指定作业名
#SBATCH -p base # 指定队列
#SBATCH -N 1 # 请求节点数
#SBATCH -n 100 # 请求核心数
#SBATCH --gres=gpu:0 # 请求gpu数
#SBATCH --mem=200G
#SBATCH -o logs/%j.trimmomatic # 标准输出文件
#SBATCH -e logs/%j.trimmomatic-error # 错误输出文件

perl Run_trimmomatic.pl
```

## 2. 下载其他夜行鱼基因组
```bash
# 1. Myripristis murdjan
# h2076@h2076 Fri Nov 20 2026 10:51:54 ~/Nocturnal_fish
nohup wget https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/902/150/065/GCF_902150065.1_fMyrMur1.1/GCF_902150065.1_fMyrMur1.1_genomic.fna.gz > Myripristis_murdjan_genome_download.txt 2>&1 &
# [1] 2379034
nohup wget https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/902/150/065/GCF_902150065.1_fMyrMur1.1/GCF_902150065.1_fMyrMur1.1_genomic.gff.gz > Myripristis_murdjan_gff_download.txt 2>&1 &
# [2] 2379085

# 2. Silurus meridionalis
nohup wget https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/014/805/685/GCF_014805685.1_ASM1480568v1/GCF_014805685.1_ASM1480568v1_genomic.fna.gz > Silurus_meridionalis_genome_download.txt 2>&1 &
# [3] 2379425
nohup wget https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/014/805/685/GCF_014805685.1_ASM1480568v1/GCF_014805685.1_ASM1480568v1_genomic.gff.gz > Silurus_meridionalis_gff_download.txt 2>&1 &
# [4] 2379442

# 2. 将数据传输至服务器
# (base) shichuang001@login01 五 11月 20 2026 18:59:48 ~/jlkang/Nocturnal_fish_revision
mkdir aother_two_nocturnal_fish; cd aother_two_nocturnal_fish
# (base) shichuang001@login01 五 11月 20 2026 19:00:18 ~/jlkang/Nocturnal_fish_revision/aother_two_nocturnal_fish
scp -P 20231 h2076@sxycloud1.top:~/Nocturnal_fish/GCF_*.gz ./
gzip -d *.gz

# 3. 获得最长pep和nuc
# agat_sp_keep_longest_isoform.pl --gff Myripristis_murdjan.gff -o longest_gff/Myripristis_murdjan.longest.gff3
# gffread -g Myripristis_murdjan.fna -x longest_nuc/Myripristis_murdjan.cds -y longest_pep/Myripristis_murdjan.pep longest_gff/Myripristis_murdjan.longest.gff3
# (agat) shichuang001@login01 六 11月 21 2026 12:27:39 ~/jlkang/Nocturnal_fish_revision/aother_two_nocturnal_fish
mkdir longest_gff/ longest_nuc/ longest_pep/

# 4. busco assessment
# (busco) shichuang001@login01 一 11月 30 2026 16:55:31 ~/jlkang/Nocturnal_fish_revision/aother_two_nocturnal_fish/longest_pep
conda activate busco
sbatch Run_busco.sh
# Submitted batch job 940819

# 5. 合并已有基因组物种中所有single_copy_busco_sequences
# (base) shichuang001@login01 一 11月 30 2026 18:53:10 ~/jlkang/Nocturnal_fish_revision/aother_two_nocturnal_fish/longest_pep
mkdir pep_orthofinder
perl merge_busco_genome.pl

# 6. 修改序列文件的header，改成"物种名+$i"
# (base) shichuang001@login01 一 11月 30 2026 22:36:12 ~/jlkang/Nocturnal_fish_revision/aother_two_nocturnal_fish/longest_pep/pep_orthofinder
mkdir nuc/ pep/
perl reformat_name.pl
```

- **reformat_name.pl**
```perl
#!/usr/bin/perl
use strict;
use warnings;

my @spes=qw(Myripristis_murdjan Silurus_meridionalis);
foreach my $spe (@spes) {
	my (%hash1, %hash2);
	my ($name1, $name2);
	my @targets;
	
	my $pepin=$spe.".fasta";
	open PEPIN, $pepin or die "can not open $pepin:$!\n";
	while (<PEPIN>) {
		chomp;
		if (/>/) {
			s/>//;
			$name1=$_;
			push @targets, $name1;
		} else {
			$hash1{$name1}.=$_;
		}
	}
	close PEPIN;

	my $nucin="../../longest_nuc/$spe.cds";
	open NUCIN, $nucin or die "can not open $nucin:$!\n";
	while (<NUCIN>) {
		chomp;
		if (/>/) {
			s/>//;
			$name2=$_;
		} else {
			$hash2{$name2}.=$_;
		}		
	}
	close NUCIN;

	my $pepout="pep/$pepin";
	open PEPOUT, ">$pepout" or die "can not create $pepout\n";

	my $nucout="nuc/$pepin";
	open NUCOUT, ">$nucout" or die "can not create $nucout\n";

	my $i;
	foreach my $id (@targets) {
		$i++;
		my $name=$spe."_$i";
		my $pepseq=$hash1{$id};
		my $nucseq=$hash2{$id};

		print PEPOUT ">$name\n$pepseq\n";
		print NUCOUT ">$name\n$nucseq\n";
	}
	close PEPOUT;
	close NUCOUT;
}
```

- **merge_busco_genome.pl**
```perl
#!/usr/bin/perl
use strict;
use warnings;

my $dir = "pep_orthofinder";

my @spes = qw(
    Myripristis_murdjan Silurus_meridionalis
);

foreach my $spe (@spes) {

    my $base = "${spe}_BUSCO/run_actinopterygii_odb12.2/busco_sequences";

    my $sing_dir = "$base/single_copy_busco_sequences";

    my @sings  = glob("$sing_dir/*.faa");

    my @fas = (@sings);

    die "No BUSCO files found for $spe\n" unless @fas;

    my $output = "$dir/$spe.fasta";

    open my $OUT, ">", $output
        or die "Cannot write $output: $!\n";

    foreach my $fa (@fas) {

        open my $IN, "<", $fa
            or die "Cannot open $fa: $!\n";

        while (<$IN>) {
            print $OUT $_;
        }

        close $IN;
    }

    close $OUT;

    print "$spe: ", scalar(@fas), " BUSCO files merged\n";
}
```

**Run_busco.sh**
```bash
#!/bin/bash
#SBATCH -J busco # 指定作业名
#SBATCH -p base # 指定队列
#SBATCH -N 1 # 请求节点数
#SBATCH -n 100 # 请求核心数
#SBATCH --gres=gpu:0 # 请求gpu数
#SBATCH -o logs/%j.busco # 标准输出文件
#SBATCH -e logs/%j.busco-error # 错误输出文件

busco -i Myripristis_murdjan.pep -o Myripristis_murdjan_BUSCO -l ~/yichengyu/OrthoDB/actinopterygii_odb12.2 -m proteins -c 100 --offline
busco -i Silurus_meridionalis.pep -o Silurus_meridionalis_BUSCO -l ~/yichengyu/OrthoDB/actinopterygii_odb12.2 -m proteins -c 100 --offline
```

- **Get_longest_pep.sh**
```bash
#!/bin/bash
#SBATCH -J agat # 指定作业名
#SBATCH -p base # 指定队列
#SBATCH -N 1 # 请求节点数
#SBATCH -n 1 # 请求核心数
#SBATCH --gres=gpu:0 # 请求gpu数
#SBATCH --mem=200G
#SBATCH -o logs/%j.agat # 标准输出文件
#SBATCH -e logs/%j.agat-error # 错误输出文件

agat_sp_keep_longest_isoform.pl --gff Myripristis_murdjan.gff -o longest_gff/Myripristis_murdjan.longest.gff3
gffread -g Myripristis_murdjan.fna -x longest_nuc/Myripristis_murdjan.cds -y longest_pep/Myripristis_murdjan.pep longest_gff/Myripristis_murdjan.longest.gff3
agat_sp_keep_longest_isoform.pl --gff Silurus_meridionalis.gff -o longest_gff/Silurus_meridionalis.longest.gff3
gffread -g Silurus_meridionalis.fna -x longest_nuc/Silurus_meridionalis.cds -y longest_pep/Silurus_meridionalis.pep longest_gff/Silurus_meridionalis.longest.gff3
```

## 3. 基于BUSCO运行结果检测每个转录组的单拷贝序列
```bash
# (busco) shichuang001@login01 四 11月 19 2026 11:39:14 ~/jlkang
mkdir Nocturnal_fish_revision; cd Nocturnal_fish_revision

# 1. 运行busco
# 把之前用于寻找orthogroups的nuc和pep序列copy至~/jlkang/Nocturnal_fish_revision/Orthologous
# (base) shichuang001@login01 四 11月 19 2026 13:10:48 ~/jlkang/Nocturnal_fish_revision/Orthologous/pep
conda activate busco
# busco -i Species1.pep -o Species1_BUSCO -l actinopterygii_odb12 -m proteins -c 20
# (busco) shichuang001@login01 四 11月 19 2026 13:33:00 ~/jlkang/Nocturnal_fish_revision/Orthologous/pep
vi run_busco.pl; vi run_busco.sh
sbatch run_busco.sh
# Submitted batch job 931233

# 2. 统计每个物种有多少条序列被认为是single copy genes和multi_copy_busco_sequences
# (busco) shichuang001@login01 四 11月 19 2026 14:53:29 ~/jlkang/Nocturnal_fish_revision/Orthologous/pep
perl count_genes_nb.pl

# 3. 把所有转录组的BUSCO结果进行整合：把multi_copy_busco_sequences, fragmented_busco_sequences, single_copy_busco_sequences合并到一个文件
# 只选择总的BUSCO基因数目>=4000的物种
perl count_genes_nb.pl|perl -alne 'print if $F[-1]>=4000'
# (busco) shichuang001@login01 一 11月 30 2026 18:00:27 ~/jlkang/Nocturnal_fish_revision/Orthologous/pep
mkdir pep_orthofinder
# 合并BUSCO结果文件中的序列
perl merge_busco_transcriptome.pl

# 4. 合并已有基因组物种中所有single_copy_busco_sequences
perl merge_busco_genome.pl

# 5. 修改序列文件的header，改成"物种名+$i"
# (base) shichuang001@login01 一 11月 30 2026 23:16:32 ~/jlkang/Nocturnal_fish_revision/orthofinder/
mkdir nuc/ pep/
perl reformat_name.pl
```

- **reformat_name.pl**
```perl
#!/usr/bin/perl
use strict;
use warnings;

my %hash=(
	'Acrassiceps'      => 'Apogon_crassiceps',
	'Acura'            => 'Amblyglyphidodon_curacao',
	'Apoly'            => 'Acanthochromis_polyacanthus',
	'Cmacrodon'        => 'Cheilodipterus_macrodon',
	'Cquinquelineatus' => 'Cheilodipterus_quinquelineatus',
	'Daru'             => 'Dascyllus_aruanus',
	'Fugu'             => 'Takifugu_rubripes',
	'Medaka'           => 'Oryzias_latipes',
	'Oangustatus'      => 'Ostorhinchus_angustatus',
	'Ocompressus'      => 'Ostorhinchus_compressus',
	'Ocyanosoma'       => 'Ostorhinchus_cyanosoma',
	'Onovemfasciatus'  => 'Ostorhinchus_novemfasciatus',
	'Padel'            => 'Pomacentrus_adelus',
	'Platyfish'        => 'Xiphophorus_maculatus',
	'Pol'             => 'Pomacentrus_moluccensis',
	'Stickleback'      => 'Gasterosteus_aculeatus',
	'Tzosterophora'    => 'Taeniamia_zosterophora',
	'Zebrafish'        => 'Danio_rerio'
);

my @spes=qw(Acrassiceps Acura Apoly Cmacrodon 
	Cquinquelineatus Daru Fugu Medaka Oangustatus 
	Ocompressus Ocyanosoma Onovemfasciatus Padel
	Platyfish Pmol Stickleback Tzosterophora Zebrafish);

foreach my $spe (@spes) {
	my (%hash1, %hash2);
	my ($name1, $name2);
	my @targets;
	
	my $pepin=$spe.".fasta";
	open PEPIN, $pepin or die "can not open $pepin:$!\n";
	while (<PEPIN>) {
		chomp;
		if (/>/) {
			s/>//;
			$name1=$_;
			push @targets, $name1;
		} else {
			$hash1{$name1}.=$_;
		}
	}
	close PEPIN;

	my $nucin="../../nuc/$spe.fas";
	open NUCIN, $nucin or die "can not open $nucin:$!\n";
	while (<NUCIN>) {
		chomp;
		if (/>/) {
			s/>//;
			$name2=$_;
		} else {
			$hash2{$name2}.=$_;
		}		
	}
	close NUCIN;

	my $pepout="pep/$hash{$spe}.fasta";
	open PEPOUT, ">$pepout" or die "can not create $pepout\n";

	my $nucout="nuc/$hash{$spe}.fasta";
	open NUCOUT, ">$nucout" or die "can not create $nucout\n";

	my $i;
	foreach my $id (@targets) {
		$i++;
		my $name=$hash{$spe}."_$i";
		my $pepseq=$hash1{$id};
		my $nucseq=$hash2{$id};

		print PEPOUT ">$name\n$pepseq\n";
		print NUCOUT ">$name\n$nucseq\n";
	}
	close PEPOUT;
	close NUCOUT;
}
```

- **merge_busco_genome.pl**
```perl
#!/usr/bin/perl
use strict;
use warnings;

my $dir = "pep_orthofinder";

my @spes = qw(
    Apoly Fugu Medaka
    Stickleback Zebrafish
    Platyfish
);

foreach my $spe (@spes) {

    my $base = "${spe}_BUSCO/run_actinopterygii_odb12.2/busco_sequences";

    my $sing_dir = "$base/single_copy_busco_sequences";

    my @sings  = glob("$sing_dir/*.faa");

    my @fas = (@sings);

    die "No BUSCO files found for $spe\n" unless @fas;

    my $output = "$dir/$spe.fasta";

    open my $OUT, ">", $output
        or die "Cannot write $output: $!\n";

    foreach my $fa (@fas) {

        open my $IN, "<", $fa
            or die "Cannot open $fa: $!\n";

        while (<$IN>) {
            print $OUT $_;
        }

        close $IN;
    }

    close $OUT;

    print "$spe: ", scalar(@fas), " BUSCO files merged\n";
}
```


- **merge_busco_transcriptome.pl**
```perl
#!/usr/bin/perl
use strict;
use warnings;

my $dir = "pep_orthofinder";

my @spes = qw(
    Acrassiceps Acura Cmacrodon Cquinquelineatus
    Daru Oangustatus Ocompressus Ocyanosoma
    Onovemfasciatus Padel Pmol Tzosterophora
);

foreach my $spe (@spes) {

    my $base = "${spe}_BUSCO/run_actinopterygii_odb12.2/busco_sequences";

    my $frag_dir = "$base/fragmented_busco_sequences";
    my $muti_dir = "$base/multi_copy_busco_sequences";
    my $sing_dir = "$base/single_copy_busco_sequences";

    my @frags  = glob("$frag_dir/*.faa");
    my @multis = glob("$muti_dir/*.faa");
    my @sings  = glob("$sing_dir/*.faa");

    my @fas = (@frags, @multis, @sings);

    die "No BUSCO files found for $spe\n" unless @fas;

    my $output = "$dir/$spe.fasta";

    open my $OUT, ">", $output
        or die "Cannot write $output: $!\n";

    foreach my $fa (@fas) {

        open my $IN, "<", $fa
            or die "Cannot open $fa: $!\n";

        while (<$IN>) {
            print $OUT $_;
        }

        close $IN;
    }

    close $OUT;

    print "$spe: ", scalar(@fas), " BUSCO files merged\n";
}
```

- **count_genes_nb.pl**
```perl
#!/usr/bin/perl
use strict;
use warnings;
use Parallel::ForkManager;

my $i;
my @buscos=<*_BUSCO>;
# /run_actinopterygii_odb12.2/busco_sequences/single_copy_busco_sequences/*.faa
foreach my $busco (@buscos) {
	$i++;
	print "Species\tSCGs_nb\tMCGs_nb\tFrag_nb\tTotal_nb\n" if $i==1;
	(my $spe)=$busco=~/(.*?)_BUSCO/;
	my @scgs=<$busco/run_actinopterygii_odb12.2/busco_sequences/single_copy_busco_sequences/*.faa>;
	my $nb1 = @scgs;
	
	my @mcgs=<$busco/run_actinopterygii_odb12.2/busco_sequences/multi_copy_busco_sequences/*.faa>;
	my $nb2 = @mcgs;

	my @fras=<$busco/run_actinopterygii_odb12.2/busco_sequences/fragmented_busco_sequences/*.faa>;
	my $nb3 =@fras;

	my $Tnb =$nb1+$nb2+$nb3;
	print "$spe\t$nb1\t$nb2\t$nb3\t$Tnb\n";
}
```

- **run_busco.pl**
```perl
#!/usr/bin/perl
use strict;
use warnings;
use Parallel::ForkManager;

# transcriptome assembly: busco -i Species1.pep -o Species1_BUSCO -l ~/yichengyu/OrthoDB/actinopterygii_odb12.2 -m proteins -c 20 --offline
my @cmds;
my @fas=<*.fas>;
foreach my $fa (@fas) {
	(my $spe)=$fa=~/(.*?)\.fas/;
	my $output=$spe."_BUSCO";
	my $cmd="busco -i $fa -o $output -l ~/yichengyu/OrthoDB/actinopterygii_odb12.2 -m proteins -c 50 --offline";
	push @cmds, $cmd;
}

my $manager = new Parallel::ForkManager(2);
foreach my $cmd (@cmds) {
	$manager->start and next;
	system($cmd);
	$manager->finish;
}
$manager -> wait_all_children;
```

- **run_busco.sh**
```bash
#!/bin/bash
#SBATCH -J busco # 指定作业名
#SBATCH -p base # 指定队列
#SBATCH -N 1 # 请求节点数
#SBATCH -n 100 # 请求核心数
#SBATCH --gres=gpu:0 # 请求gpu数
#SBATCH --mem=200G
#SBATCH -o logs/%j.busco # 标准输出文件
#SBATCH -e logs/%j.busco-error # 错误输出文件

perl run_busco.pl
```

## 4. 运行Orthofinder
```bash
# (base) shichuang001@login01 一 11月 30 2026 23:11:56 ~/jlkang/Nocturnal_fish_revision
mkdir orthofinder; cd orthofinder
# (base) shichuang001@login01 一 11月 30 2026 23:13:02 ~/jlkang/Nocturnal_fish_revision/orthofinder
mkdir nuc/ pep/
cd nuc/
# (base) shichuang001@login01 一 11月 30 2026 23:15:14 ~/jlkang/Nocturnal_fish_revision/orthofinder/nuc
cp ~/jlkang/Nocturnal_fish_revision/Pterapogon_kauderni_our/Trinity_out.Trinity.fasta.transdecoder_dir/pep_orthofinder/nuc/*.fasta ./
cp ~/jlkang/Nocturnal_fish_revision/aother_two_nocturnal_fish/longest_pep/pep_orthofinder/nuc/*.fasta ./
cp ~/jlkang/Nocturnal_fish_revision/Orthologous/pep/pep_orthofinder/nuc/*fasta ./

cd ../pep
# (base) shichuang001@login01 一 11月 30 2026 23:18:42 ~/jlkang/Nocturnal_fish_revision/orthofinder/pep
cp ~/jlkang/Nocturnal_fish_revision/Pterapogon_kauderni_our/Trinity_out.Trinity.fasta.transdecoder_dir/pep_orthofinder/pep/*.fasta ./
cp ~/jlkang/Nocturnal_fish_revision/aother_two_nocturnal_fish/longest_pep/pep_orthofinder/pep/*.fasta ./
cp ~/jlkang/Nocturnal_fish_revision/Orthologous/pep/pep_orthofinder/pep/*fasta ./

# 1. 先检测是否有类似pep/里面的序列是否有类似核苷酸的，如果有则去掉
# (base) shichuang001@login01 一 11月 30 2026 23:26:48 ~/jlkang/Nocturnal_fish_revision/orthofinder/pep
perl find_suspicious_proteins.pl # 没有

# 2. 去掉序列里面的"."
# (base) shichuang001@login01 一 11月 30 2026 23:33:14 ~/jlkang/Nocturnal_fish_revision/orthofinder/pep
mkdir Revise
perl remove_dot.pl

# 3. 运行Orthofinder
# (base) shichuang001@login01 一 11月 30 2026 23:38:59 ~/jlkang/Nocturnal_fish_revision/orthofinder/pep/Revise
conda activate orthofinder_env
sbatch orthofinder.sh
# Submitted batch job 941473

# 4. Annotation
# 4.1 所有物种的序列通过diamond比对至swiss-prot
# (base) shichuang001@login01 二 12月 01 2026 22:37:44 ~/jlkang/Nocturnal_fish_revision/orthofinder/pep/Revise/OrthoFinder/Results_Nov30/Annotation
vi run_diamond.pl
sbatch run_diamond.sh
# Submitted batch job 941584
# 4.2 选出注释出现频率最高的基因名字作为Orthogroup的代表性名字
perl generate_nm_for_orth.pl
# 4.3 GO/KEGG注释
# (base) shichuang001@login01 二 12月 01 2026 22:50:37 ~/jlkang/Nocturnal_fish_revision/orthofinder/pep/Revise/OrthoFinder/Results_Nov30/Annotation
conda activate eggnog
cat ~/jlkang/Nocturnal_fish_revision/orthofinder/pep/Revise/*.fasta > all_species.protein.fas
cp ~/jlkang/Carangoidei_evolution/Revise/longest_pep/OrthoFinder/Results_Nov03/Annotation/run_emapper.sh ./
sbatch run_emapper.sh
# Submitted batch job 941587

# 5. 筛选orthogroups
# 5.1 要求8个具有基因组的鱼类基因拷贝数为1或者0，两个夜行鱼的拷贝严格控制为1:1
# 5.2 在满足第一个条件下，8个夜行性的天竺鲷中至少有一个物种存在拷贝，同时日行性的天竺鲷(班盖天竺鲷: Pterapogon kauderni)至少存在一个拷贝
# (eggnog) shichuang001@login01 二 12月 01 2026 22:55:26 ~/jlkang/Nocturnal_fish_revision/orthofinder/pep/Revise/OrthoFinder/Results_Nov30/Orthogroups
perl filter_target_orths.pl > Orthogroups.GeneCount_target.tsv 
# 4204个target orthogroups
# 5.3. 其中1112个orthogroups(满足8个具有基因组的鱼类基因拷贝数为1:1:1:1:1:1:1:1，并且其余鱼类均具有>=1的拷贝)将用于Hyphy分析
# 5.4. 在剩余的orthogroups里面找phototransduction和core clock genes
# 5.5. 假如没有找到，继续在非1:1的orthogroup里面找，这部分基因的分析只限于具有基因组的鱼类

# 5.5 在所有的4204个target orthogroups，每个物种只保留一个拷贝(保留最长的那个拷贝)
# (base) shichuang001@login01 三 12月 02 2026 00:13:51 ~/jlkang/Nocturnal_fish_revision/orthofinder/pep/Revise/OrthoFinder/Results_Nov30/Orthogroups
perl select_longest_protein_per_orthogroup.pl > Orthogroups_target.tsv

# 5.6 Hyphy正选择分析
# 1112个orthogroups(满足8个具有基因组的鱼类基因拷贝数为1:1:1:1:1:1:1:1，并且其余鱼类均具有>=1的拷贝)
# (base) shichuang001@login01 三 12月 02 2026 11:34:03 ~/jlkang/Nocturnal_fish_revision/orthofinder/pep/Revise/OrthoFinder/Results_Nov30/Orthogroups
less Orthogroups_target.tsv|perl -alne '@F=split /\t/;my $j;for ($i=3;$i<@F;$i++){$j++ if $F[$i]};print if $j==21' > Orthogroups_target_SCGs.tsv
```

- **select_longest_protein_per_orthogroup.pl**
```perl
#!/usr/bin/perl
use strict;
use warnings;
use File::Basename;

my (%hash1, %hash2, %hash3);

# --------------------------------------------------
# 1. Read target orthogroups
# --------------------------------------------------

my $targ = "Orthogroups.GeneCount_target.tsv";

open my $TARG, "<", $targ
    or die "Cannot open $targ: $!\n";

while (<$TARG>) {
    chomp;
    next if /^Orthogroup/;

    my @a = split /\t/, $_, -1;
    $hash1{$a[0]} = 1;
}

close $TARG;


# --------------------------------------------------
# 2. Read protein FASTA
# --------------------------------------------------

my $Tfa = "../Annotation/all_species.protein.fas";

open my $TFA, "<", $Tfa
    or die "Cannot open $Tfa: $!\n";

my $name;

while (<$TFA>) {
    chomp;

    if (/^>(\S+)/) {
        $name = $1;
        $hash2{$name} = "";
    }
    else {
        s/\s+//g;
        $hash2{$name} .= $_ if defined $name;
    }
}

close $TFA;


# --------------------------------------------------
# 3. Read orthogroup representative gene annotation
# --------------------------------------------------

my $anno = "../Annotation/Orthogroup_representative_gene.txt";

open my $ANNO, "<", $anno
    or die "Cannot open $anno: $!\n";

while (<$ANNO>) {
    chomp;

    next if /^Orthogroup/;

    my @a = split /\t/, $_, -1;

    $hash3{$a[0]} = [
        $a[1] // "",
        $a[-1] // ""
    ];
}

close $ANNO;


# --------------------------------------------------
# 4. Read Orthogroups.tsv and select longest protein
# --------------------------------------------------

my $orth = "Orthogroups.tsv";

my @headers;

open my $ORTH, "<", $orth
    or die "Cannot open $orth: $!\n";

while (<$ORTH>) {

    chomp;

    my @a = split /\t/, $_, -1;

    # Read header
    if (/^Orthogroup/) {

        @headers = @a;

        print join("\t",
            "Gene_name",
            "Gene_description",
            @headers
        ), "\n";

        next;
    }

    # Only retain target OGs
    next unless exists $hash1{$a[0]};

    my $og = $a[0];

    my @annotation = @{ $hash3{$og} // ["", ""] };

    my @output = (
        @annotation,
        $og
    );

    # Process each species
    for (my $i = 1; $i < @headers; $i++) {

        my $cell = $a[$i] // "";

        # No gene in this species
        if ($cell eq "" || $cell eq "-") {
            push @output, "";
            next;
        }

        # Extract gene IDs
        my @genes = split /,/, $cell;

        my ($best_id, $best_len);

        foreach my $gene (@genes) {

            $gene =~ s/^\s+|\s+$//g;

            next if $gene eq "";

            # Check whether protein sequence exists
            unless (exists $hash2{$gene}) {
                warn "Missing protein sequence: $gene (OG: $og)\n";
                next;
            }

            my $len = length($hash2{$gene});

            # Select the longest protein
            if (!defined $best_len || $len > $best_len) {
                $best_len = $len;
                $best_id = $gene;
            }
        }

        push @output, defined $best_id ? $best_id : "";
    }

    print join("\t", @output), "\n";
}

close $ORTH;
```

- **filter_target_orths.pl**
```perl
#!/usr/bin/perl
use strict;
use warnings;

my %hash1=(
    'Acanthochromis_polyacanthus' => '1',
    'Takifugu_rubripes'           => '1',
    'Oryzias_latipes'             => '1',
    'Xiphophorus_maculatus'       => '1',
    'Gasterosteus_aculeatus'      => '1',
    'Danio_rerio'                 => '1',
    'Myripristis_murdjan'         => '1',
    'Silurus_meridionalis'        => '1'
);

my %hash3=(
    'Apogon_crassiceps'              => '1',
    'Cheilodipterus_macrodon'        => '1',
    'Cheilodipterus_quinquelineatus' => '1',
    'Ostorhinchus_angustatus'        => '1',
    'Ostorhinchus_compressus'        => '1',
    'Ostorhinchus_cyanosoma'         => '1',
    'Ostorhinchus_novemfasciatus'    => '1',
    'Taeniamia_zosterophora'         => '1'	
);

my (@headers, @ids); my %hash2;
my $orth="Orthogroups.GeneCount.tsv";
open ORTH, $orth or die "can not open $orth:$!\n";
while (<ORTH>) {
    chomp;
    my @a=split;
    if (/^Orthogroup/) {
        @headers=@a;
        print "$_\n";
    } else {
        push @ids, $a[0];
        for (my $i = 1; $i < @a-1; $i++) {
            $hash2{$a[0]}->{$headers[$i]}={
                'nb'   => $a[$i],
                'info' => $_
            };
        }
    }
}

foreach my $id (@ids) {
    my ($j, $k, $info);
    foreach my $spe (sort keys %hash1) {
        if ($hash2{$id}->{$spe}->{'nb'}==1 || $hash2{$id}->{$spe}->{'nb'}==0) {
            $j++;
            $info=$hash2{$id}->{$spe}->{'info'} if $j==1;
        }
    }

    for (my $i = 1; $i < 22; $i++) {
        next if $hash1{$headers[$i]};
        $k++ if $hash2{$id}->{$headers[$i]}->{'nb'} >=1 && $hash3{$headers[$i]};
    }

    if ($j && $k && $j==8 && $k>=2 && $hash2{$id}->{'Pterapogon_kauderni'}->{'nb'} >=1 && $hash2{$id}->{'Myripristis_murdjan'}->{'nb'}==1 && $hash2{$id}->{'Silurus_meridionalis'}->{'nb'}==1) {
        print "$info\n";
    }
}
```

- **run_diamond.pl**
```perl
#!/usr/bin/perl
use strict;
use warnings;
use File::Basename;

# diamond blastp -q ~/jlkang/Carangoidei_evolution/Revise/longest_pep/Alectis_indicus.fas -e 1e-5 --sensitive -k 1 -d ~/jlkang/database/SwissProt.fasta --threads 100 --out Alectis_indicus.diamond.result
my @fas=<~/jlkang/Nocturnal_fish_revision/orthofinder/pep/Revise/*.fasta>;
foreach my $fa (@fas) {
        (my $name)=basename($fa)=~/(.*)\.fasta/;
        my $result=$name.".diamond.result";
        my $cmd="diamond blastp -q $fa -e 1e-5 --sensitive -k 1 -d ~/jlkang/Carangoidei_evolution/Revise/longest_pep/OrthoFinder/Results_Nov03/Annotation/uniprot_sprot.fasta --threads 100 --out $result";
        system($cmd);
}
```

- **run_diamond.sh**
```bash
#!/bin/bash
#SBATCH -J diamond # 指定作业名
#SBATCH -p base # 指定队列
#SBATCH -N 1 # 请求节点数
#SBATCH -n 100 # 请求核心数
#SBATCH --gres=gpu:0 # 请求gpu数
#SBATCH -o logs/%j.diamond # 标准输出文件
#SBATCH -e logs/%j.diamond-error # 错误输出

perl run_diamond.pl
```

- **orthofinder.sh**
```bash
#!/bin/bash
#SBATCH -J orthofinder # 指定作业名
#SBATCH -p base # 指定队列
#SBATCH -N 1 # 请求节点数
#SBATCH -n 100 # 请求核心数
#SBATCH --gres=gpu:0 # 请求gpu数
#SBATCH -o logs/%j.orthofinder # 标准输出文件
#SBATCH -e logs/%j.orthofinder_error # 错误输出文件
echo ${SLURM_JOB_NODELIST} # 作业占用节点列表
echo start on $(date) # 开始时间
orthofinder -f ./ -t 100 # 执行命令
echo end on $(date) # 结束时间
```

- **remove_dot.pl**
```perl
#!/usr/bin/perl
use strict;
use warnings;

my @fas=<*.fasta>;
foreach my $fa (@fas) {
    my $new="Revise/".$fa."1";
    open NEW, ">$new" or die "can not open $new\n";
    open FA, $fa or die "can not open $fa\n";
    while (<FA>) {
        chomp;
        if (/>/) {
            print NEW "$_\n";
        } else {
            s/\.//g;
            print NEW "$_\n";
        }
    }
    # print "mv $new Revise/$fa";
    system("mv $new Revise/$fa");
}
```

## 5. Hyphy正选择分析
### 5.1 严格单拷贝基因
#### 5.1.1 prepare input for paml and Hyphy
```bash
# (base) shichuang001@login01 三 12月 02 2026 11:34:53 ~/jlkang/Nocturnal_fish_revision/orthofinder/pep/Revise/OrthoFinder/Results_Nov30/Orthogroups
mkdir paml_input; cd paml_input
# (base) shichuang001@login01 三 12月 02 2026 11:58:16 ~/jlkang/Nocturnal_fish_revision/orthofinder/pep/Revise/OrthoFinder/Results_Nov30/Orthogroups/paml_input
cp ~/jlkang/Carangoidei_evolution/Revise/longest_pep/OrthoFinder/Results_Nov03/Orthogroups/paml_input/prepare_input_paml.pl ./
vi prepare_input_paml_parallel.pl
less ../Orthogroups_target_SCGs.tsv |head -n 1|perl -alne '@F=split;for ($i=3;$i<@F;$i++){$nm=$F[$i].".fasta";print "$F[$i]\t$nm\t$nm"}' > correlation.txt
less ../Orthogroups_target_SCGs.tsv|perl -alne '@F=split /\t/;next if /^Gene_name/;my $info;for ($i=2;$i<@F;$i++){$info.=$F[$i]."\t";}$info=~s/\s+$//;print $info' > ortho_list.txt
cp ~/jlkang/Carangoidei_evolution/Revise/longest_pep/OrthoFinder/Results_Nov03/Orthogroups/paml_input/run_prepare.sh ./
sbatch run_prepare.sh
# Submitted batch job 941650

# 1. 将final_orth_input_paml.txt里面orthid目录里面的核苷酸翻译成蛋白
# (base) shichuang001@login01 三 12月 02 2026 14:51:41 ~/jlkang/Nocturnal_fish_revision/orthofinder/pep/Revise/OrthoFinder/Results_Nov30/Orthogroups/paml_input
cp ~/jlkang/Carangoidei_evolution/Revise/longest_pep/OrthoFinder/Results_Nov03/Orthogroups/paml_input/Tranlate_nuc_pep.pl ./
cp ~/jlkang/Carangoidei_evolution/Revise/longest_pep/OrthoFinder/Results_Nov03/Orthogroups/paml_input/Translate.sh ./
sbatch Translate.sh
# Submitted batch job 941661

# 2. 将final_orth_input_paml.txt里面orthid目录里面蛋白序列依次连接起来，进行系统发育树构建
# (base) shichuang001@login01 三 12月 02 2026 15:25:16 ~/jlkang/Nocturnal_fish_revision/orthofinder/pep/Revise/OrthoFinder/Results_Nov30/Orthogroups/paml_input
perl concatenate_pep_SCGs.pl > concatenated_pep_SCGs.fasta
# 2.1 用iqtree进行构树: iqtree -s concatenated_pep_SCGs.fasta -o Danio_rerio --seqtype AA -T 32 -B 1000 -m MFP
sbatch iqtree.sh
# Submitted batch job 941666
```

- **concatenate_pep_SCGs.pl**
```perl
use strict;
use warnings;
use Parallel::ForkManager;

my %hash; my $i; my @spes;
my $orth="final_orth_input_paml.txt";
open ORTH, $orth or die "can not open $orth:$!\n";
while (<ORTH>) {
        chomp;
        $i++;
        my $fasta="$_/final_alignment_pep.fa";
        my $spe;
        open FASTA, $fasta or die "can not open $fasta:$!\n";
        while (<FASTA>) {
                chomp;
                if (/>/) {
                        s/>//;
                        $spe=$_;
                        push @spes, $spe if $i==1;
                } else {
                        $hash{$spe}.=$_;
                }
        }
}

foreach my $sp (@spes) {
        print ">$sp\n$hash{$sp}\n";
}
```

### 5.2 phototransduction pathway genes和core clock genes
```bash
# (base) shichuang001@login01 三 12月 02 2026 15:55:01 ~/jlkang/Nocturnal_fish_revision/orthofinder/pep/Revise/OrthoFinder/Results_Nov30/
mkdir specific_genes; cd specific_genes
# (base) shichuang001@login01 三 12月 02 2026 16:03:32 ~/jlkang/Nocturnal_fish_revision/orthofinder/pep/Revise/OrthoFinder/Results_Nov30/specific_genes
vi Phototransduction_pathway_genes.txt # 8个全部在target orthogroups外，表明可能被认定为有多拷贝
vi core_clock_genes.txt # 1个在SCGs(OG0001131:RORB)，3个(OG0001285:BMAL2;OG0001846:RORA;OG0004709:PER3)在target orthogroups(除SCGs)，2个在target orthogroups外(OG0000714:CLOCK;OG0006711:PER1)
vi melatonin_genes.txt # 3个全部在target orthogroups外，表明可能被认定为有多拷贝

# 1. 针对这些基因分别进行基因树的构建
# 1.1. Phototransduction_pathway_genes
# 1.1.1. OG0000278: GUCY2F
# (base) shichuang001@login01 三 12月 02 2026 16:49:03 ~/jlkang/Nocturnal_fish_revision/orthofinder/pep/Revise/OrthoFinder/Results_Nov30/specific_genes
mkdir Phototransduction melatonin core_clock_genes
# (base) shichuang001@login01 三 12月 02 2026 16:50:24 ~/jlkang/Nocturnal_fish_revision/orthofinder/pep/Revise/OrthoFinder/Results_Nov30/specific_genes/Phototransduction

```

- **Phototransduction_pathway_genes.txt**
```txt
Orthogroup	RepresentativeGene	Count	TotalGenes	Ratio	Description
OG0000278	GUCY2F	34	44	34/44	Retinal guanylyl cyclase 2
OG0001120	PDE6A	28	29	28/29	Rod cGMP-specific 3',5'-cyclic phosphodiesterase subunit alpha
OG0001124	RHO	28	29	28/29	Rhodopsin
OG0001283	GRK7A	16	28	16/28	Rhodopsin kinase grk7a
OG0003477	GNAT1	19	21	19/21	Guanine nucleotide-binding protein G(t) subunit alpha-1
OG0004629	PDE6B	18	19	18/19	Rod cGMP-specific 3',5'-cyclic phosphodiesterase subunit beta
OG0007450	GNAT2	10	11	10/11	Guanine nucleotide-binding protein G(t) subunit alpha-2
OG0008083	PDE6G	7	8	7/8	Rod cGMP 3',5'-cyclic phosphodiesterase subunit gamma
```

- **core_clock_genes.txt**
```txt
Orthogroup	RepresentativeGene	Count	TotalGenes	Ratio	Description
OG0000714	CLOCK	24	34	24/34	Circadian locomoter output cycles protein kaput
OG0001285	BMAL2	14	28	14/28	Basic helix-loop-helix ARNT-like protein 2
OG0001131	RORB	28	29	28/29	Nuclear receptor ROR-beta
OG0001846	RORA	14	25	14/25	Nuclear receptor ROR-alpha
OG0004709	PER3	13	19	13/19	Period circadian protein homolog 3
OG0006711	PER1	12	13	12/13	Period circadian protein homolog 1
```

- **melatonin_genes.txt**
```txt
Orthogroup	RepresentativeGene	Count	TotalGenes	Ratio	Description
OG0001518	MTNR1AA	15	27	15/27	Melatonin receptor type 1A-A
OG0006522	AANAT	13	14	13/14	Serotonin N-acetyltransferase
OG0006670	ASMT	12	13	12/13	Acetylserotonin O-methyltransferase
```

## 把orthogroups按照注释的基因名字重新划分
```bash
# (base) shichuang001@login01 三 12月 02 2026 22:22:40 ~/jlkang/Nocturnal_fish_revision/orthofinder/pep/Revise/OrthoFinder/Results_Nov30/Annotation
perl split_orthogroups_by_gene_name.pl

```

- **split_orthogroups_by_gene_name.pl**
```perl
#!/usr/bin/perl
use strict;
use warnings;

# ============================================================
# Configuration
# ============================================================

my $unip_file = "/jinxianstor/home/shichuang001/jlkang/Carangoidei_evolution/Revise/longest_pep/OrthoFinder/Results_Nov03/Annotation/uniprot_sprot.fasta";
my $orth_file  = "../Orthogroups/Orthogroups.tsv";

my $out_file   = "Orthogroups_by_gene_name.tsv";
my $count_file = "Orthogroups_by_gene_name.GeneCount.tsv";
my $rep_file   = "Orthogroup_by_gene_name_representative_gene.txt";
my $map_file   = "Orthogroups_split_mapping.tsv";
my $log_file   = "Orthogroups_split.log";


# ============================================================
# 1. Read DIAMOND results
# ============================================================

my %blastp;

my @resus = sort glob("*diamond.result");

die "ERROR: No *diamond.result files found!\n"
    unless @resus;

print "Reading DIAMOND results...\n";

foreach my $resu (@resus) {

    open my $RESU, "<", $resu
        or die "Cannot open $resu: $!\n";

    while (<$RESU>) {

        chomp;
        s/\r$//;

        next if /^\s*$/;

        my @a = split /\t/, $_;

        next unless defined $a[0] && defined $a[1];

        my $query_id   = $a[0];
        my $subject_id = $a[1];

        # Keep the first hit for each query
        $blastp{$query_id} //= $subject_id;
    }

    close $RESU;
}

print "  DIAMOND files: ", scalar(keys %blastp), "\n";


# ============================================================
# 2. Read UniProt FASTA annotations
# ============================================================

my %uniprot;

print "\nReading UniProt annotations...\n";

open my $UNIP, "<", $unip_file
    or die "Cannot open $unip_file: $!\n";

while (<$UNIP>) {

    chomp;
    s/\r$//;

    next unless /^>/;

    my $header = substr($_, 1);

    my ($full_id) = $header =~ /^(\S+)/;

    next unless defined $full_id;

    # Extract accession
    my ($accession) =
        $full_id =~ /^(?:sp|tr)\|([^|]+)\|/;

    $accession = $full_id
        unless defined $accession;

    # Extract entry name
    my ($entry_name) =
        $full_id =~ /^(?:sp|tr)\|[^|]+\|([^|]+)/;

    # Extract gene name
    my ($gene_name) =
        $header =~ /\bGN=([^\s]+)/;

    # Extract protein description
    my ($description) =
        $header =~ /^\S+\s+(.*?)\s+OS=/;

    $description = "NA"
        unless defined $description && $description ne "";

    # Fallback if GN is absent
    unless (defined $gene_name && $gene_name ne "") {

        $gene_name = $entry_name // "Unknown";

        $gene_name =~ s/_.*$//;

        $gene_name = uc($gene_name);
    }

    $gene_name = uc($gene_name);

    # Store annotation
    foreach my $id ($accession, $full_id, $entry_name) {

        next unless defined $id && $id ne "";

        $uniprot{$id}->{name} = $gene_name;

        $uniprot{$id}->{description} = $description;
    }
}

close $UNIP;

print "  UniProt annotation IDs: ", scalar(keys %uniprot), "\n";


# ============================================================
# 3. Get gene annotation
# ============================================================

sub get_gene_annotation {

    my ($gene) = @_;

    return unless exists $blastp{$gene};

    my $subject_id = $blastp{$gene};

    my $lookup_id = $subject_id;

    # Example:
    # sp|Q9BWW7|SCRT1_HUMAN -> Q9BWW7

    if ($subject_id =~ /^(?:sp|tr)\|([^|]+)\|/) {

        $lookup_id = $1;
    }

    return unless exists $uniprot{$lookup_id};

    my $gene_name =
        $uniprot{$lookup_id}->{name};

    my $description =
        $uniprot{$lookup_id}->{description};

    return unless defined $gene_name && $gene_name ne "";

    return ($gene_name, $description);
}


# ============================================================
# 4. Read original Orthogroups.tsv
# ============================================================

print "\nReading original Orthogroups.tsv...\n";

open my $ORTH, "<", $orth_file
    or die "Cannot open $orth_file: $!\n";

my $header = <$ORTH>;

die "ERROR: Empty Orthogroups.tsv!\n"
    unless defined $header;

chomp $header;
$header =~ s/\r$//;

my @header = split /\t/, $header, -1;

my $species_number = scalar(@header) - 1;

die "ERROR: No species columns found!\n"
    unless $species_number > 0;

print "  Species number: $species_number\n";


# ============================================================
# 5. Group genes by Orthogroup and GeneName
# ============================================================

my %groups;
my %gene_counts;
my %gene_descriptions;

my $original_og_count = 0;
my $total_genes = 0;
my $annotated_genes = 0;
my $unannotated_genes = 0;

open my $LOG, ">", $log_file
    or die "Cannot create $log_file: $!\n";


while (<$ORTH>) {

    chomp;
    s/\r$//;

    next if /^\s*$/;

    my @a = split /\t/, $_, -1;

    my $orth_id = shift @a;

    next unless defined $orth_id && $orth_id ne "";

    die "ERROR: Unexpected number of columns in $orth_id\n"
        unless scalar(@a) == $species_number;

    $original_og_count++;

    # Process each species
    for (my $i = 0; $i < $species_number; $i++) {

        my $cell = $a[$i];

        next unless defined $cell && $cell ne "";

        my @genes = split /,\s*/, $cell;

        foreach my $gene (@genes) {

            $gene =~ s/^\s+//;
            $gene =~ s/\s+$//;

            next if $gene eq "";

            $total_genes++;

            # Obtain gene name and description
            my ($gene_name, $description) =
                get_gene_annotation($gene);

            if (defined $gene_name) {

                $gene_name = uc($gene_name);

                $annotated_genes++;

            }
            else {

                # Keep each unannotated gene separately
                $gene_name = "UNANNOTATED_$gene";

                $description = "NA";

                $unannotated_genes++;

                print $LOG
                    "UNANNOTATED\t$orth_id\t$gene\n";
            }

            # Store gene ID in corresponding species column
            push @{$groups{$orth_id}{$gene_name}[$i]}, $gene;

            # Count genes
            $gene_counts{$orth_id}{$gene_name}++;

            # Keep first description
            $gene_descriptions{$orth_id}{$gene_name} //=
                $description;
        }
    }
}

close $ORTH;


# ============================================================
# 6. Open output files
# ============================================================

print "\nWriting output files...\n";

open my $OUT, ">", $out_file
    or die "Cannot create $out_file: $!\n";

open my $COUNT, ">", $count_file
    or die "Cannot create $count_file: $!\n";

open my $REP, ">", $rep_file
    or die "Cannot create $rep_file: $!\n";

open my $MAP, ">", $map_file
    or die "Cannot create $map_file: $!\n";


# Write headers
print $OUT join("\t", @header), "\n";

print $COUNT join("\t", @header), "\n";

print $REP
    "Orthogroup\tRepresentativeGene\tCount\tTotalGenes\tRatio\tDescription\n";

print $MAP
    "OriginalOrthogroup\tNewOrthogroup\tGeneName\tTotalGenes\n";


# ============================================================
# 7. Split each Orthogroup by GeneName
# ============================================================

my $new_og_count = 0;
my $output_gene_count = 0;

foreach my $orth_id (sort keys %groups) {

    # Sort gene names:
    # 1. Higher gene count first
    # 2. Alphabetical order if counts are equal

    my @gene_names = sort {

        $gene_counts{$orth_id}{$b}
            <=>
        $gene_counts{$orth_id}{$a}

        ||

        $a cmp $b

    } keys %{$groups{$orth_id}};

    my $suffix = 0;

    foreach my $gene_name (@gene_names) {

        $suffix++;

        my $new_orth_id = "$orth_id-$suffix";

        my @output_cells;
        my @count_cells;

        push @output_cells, $new_orth_id;
        push @count_cells, $new_orth_id;

        # Process each species
        for (my $i = 0; $i < $species_number; $i++) {

            my $genes =
                $groups{$orth_id}{$gene_name}[$i];

            if (defined $genes && @$genes) {

                # Orthogroups.tsv
                push @output_cells, join(",", @$genes);

                # Orthogroups.GeneCount.tsv
                push @count_cells, scalar(@$genes);

                $output_gene_count += scalar(@$genes);

            }
            else {

                push @output_cells, "";

                push @count_cells, 0;
            }
        }

        # Output Orthogroups.tsv
        print $OUT join("\t", @output_cells), "\n";

        # Output Orthogroups.GeneCount.tsv
        print $COUNT join("\t", @count_cells), "\n";

        # ====================================================
        # Output representative gene annotation
        # ====================================================

        my $count = $gene_counts{$orth_id}{$gene_name};

        my $description =
            $gene_descriptions{$orth_id}{$gene_name} // "NA";

        my $ratio = sprintf("%.4f", $count / $count);

        print $REP join(
            "\t",
            $new_orth_id,
            $gene_name,
            $count,
            $count,
            "$count/$count",
            $description
        ), "\n";

        # ====================================================
        # Output mapping
        # ====================================================

        print $MAP join(
            "\t",
            $orth_id,
            $new_orth_id,
            $gene_name,
            $count
        ), "\n";

        $new_og_count++;
    }
}


# ============================================================
# 8. Close files
# ============================================================

close $OUT;
close $COUNT;
close $REP;
close $MAP;
close $LOG;


# ============================================================
# 9. Summary
# ============================================================

print "\n========================================\n";
print "Analysis finished!\n";
print "========================================\n";

print "Original orthogroups: $original_og_count\n";

print "New orthogroups: $new_og_count\n";

print "Total genes in original OGs: $total_genes\n";

print "Total genes in new OGs: $output_gene_count\n";

print "Annotated genes: $annotated_genes\n";

print "Unannotated genes: $unannotated_genes\n";

if ($total_genes == $output_gene_count) {

    print "\nGene count verification: PASSED\n";

}
else {

    print "\nWARNING: Gene count mismatch!\n";
}

print "\nOutput files:\n";

print "  $out_file\n";
print "  $count_file\n";
print "  $rep_file\n";
print "  $map_file\n";
print "  $log_file\n";
```
