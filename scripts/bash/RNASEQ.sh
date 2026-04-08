# ============================================================
# Chunk: align to genome
# ============================================================

##################################
# 1 align to saccer3 UCSC genome
##################################

export $PDIR
cd $PDIR
mkdir AlignToGenome
cd trimmed

# prepare commands
find *.gz | awk -F"_" '{print $2}' | awk -F"\." '{print $1}' | xargs -i echo STAR --runThreadN 16 --alignIntronMin 13 --alignIntronMax 2482 --genomeDir \$STARINX --readFilesIn ../trimmed/trimmed_{}.fq.gz --readFilesCommand zcat --outFileNamePrefix {} --outSAMtype BAM SortedByCoordinate --limitBAMsortRAM 66014249400 --outFilterMismatchNmax 4 >alignToGenome.sh

## add header to file alignToGenome.sh

#!/bin/bash
#SBATCH -A snic2017-7-121
#SBATCH -p core
#SBATCH -n 16
#SBATCH -t 6:00:00
#SBATCH -J AlignToGenome·
#SBATCH --mail-type=ALL
#SBATCH --mail-user=bingnan.li@scilifelab.se
export STARINX=/home/binli/refs/SC/SGD/genome/sacCer3_SIRV/STAR
export $PDIR
cd $PDIR/AlignToGenome
module load bioinfo-tools star/2.5.3a

## add to the very bottom to the script
rename Aligned.sortedByCoord.out.bam .bam *.bam
module load bioinfo-tools MultiQC/1.7
multiqc .
mv multiqc_report.html multiqc_STAR_Genome.html

# ============================================================
# Chunk: featurecount from bamfile
# ============================================================

## 1 count sense
interactive16
module load bioinfo-tools subread/1.5.2
module load bioinfo-tools MultiQC/1.7

export PDIR=/home/binli/memory/RNAavgSI
cd $PDIR
mkdir FeatureCounts

# export ann=/home/binli/refs/SC/SGD/ann/Chenyu/CUT_SUT_ORFT_final.gtf
export ann=/crex/proj/sllstore2017018/private/project/Trans_mem/nextflow/assets/nf-core/gtx_update2019.saf

cd FeatureCounts
featureCounts -T 16 \
	-s 2 \
	-a $ann \
	-F SAF \
	-C \
	-o CSORFcounts.txt \
	../AlignToGenome/*.bam

## trim first line also modify header
cd $PDIR/FeatureCounts
sed '1d' CSORFcounts.txt | sed 's/\.bam//g' | sed 's/\.\.\/AlignToGenome\///g' >CSORFcounts_ready.txt

#  The SAF format includes five required columns for each feature: feature
# identifier, chromosome name, start position, end position and strand.

# ============================================================
# Chunk: generate bw track with sizefactor from only coding genes
# ============================================================

#!/bin/bash
#SBATCH -A snic2017-7-121
#SBATCH -p core
#SBATCH -n 16
#SBATCH -t 6:00:00
#SBATCH -J bw_coding_norm
#SBATCH --mail-type=ALL
#SBATCH --mail-user=bingnan.li@scilifelab.se
module load bioinfo-tools
module load deepTools/3.1.0
# generate bw without bin size 1
cd /home/binli/memory/RNAavgSI/AlignToGenome

cat orfSizeFactors_deeptools.txt | parallel -j 2 --colsep '\t' -a - bamCoverage -bs=1 -p=8 --scaleFactor {2} --filterRNAstrand forward -b {1} -o ../bw_coding_norm/{1.}.watson.bw
cat orfSizeFactors_deeptools.txt | parallel -j 2 --colsep '\t' -a - bamCoverage -bs=1 -p=8 --scaleFactor {2} --filterRNAstrand reverse -b {1} -o ../bw_coding_norm/{1.}.crick.bw

# ============================================================
# Chunk: feature counts
# ============================================================

interactive20
module load bioinfo-tools subread/1.5.2
module load bioinfo-tools MultiQC/1.7

export PDIR=/home/binli/memory/RNAavgSI
cd $PDIR
mkdir FeatureCountsPromoter

# export ann=/home/binli/refs/SC/SGD/ann/Chenyu/CUT_SUT_ORFT_final.gtf
export ann=/crex/proj/sllstore2017018/private/project/Trans_mem/nextflow/assets/nf-core/promoter.saf

cd FeatureCountsPromoter
featureCounts -T 16 \
	-s 2 \
	-a $ann \
	-F SAF \
	-C \
	-o CSPromotercounts.txt \
	../AlignToGenome/*.bam

# antisense of promoter -150 -> -50 to TSS
export ann_anti=/crex/proj/sllstore2017018/private/project/Trans_mem/nextflow/assets/nf-core/promoter_anti.saf

cd FeatureCountsPromoter
featureCounts -T 16 \
	-s 2 \
	-a $ann_anti \
	-F SAF \
	-C \
	-o CSPromoter_anticounts.txt \
	../AlignToGenome/*.bam
