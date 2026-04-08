# ============================================================
# Chunk: revercomplementary
# ============================================================

slamdir=/home/binli/memory/slamseq
module load bioinfo-tools
module load gnuparallel/20180822
module load SeqKit/0.15.0
cd $slamdir/fastq
find *.fastq.gz | parallel -a - -j 16 seqkit seq --seq-type DNA -r -p {} '|' gzip -c '>' $slamdir/RCfastq/{}

# ============================================================
# Chunk: Unnamed Chunk
# ============================================================

tmux new -s slamdunkspikein

export workdir=/home/binli/memory/slamseq
export rcfastqdir=/home/binli/memory/slamseq/RCfastq
export metadir=/home/binli/memory/slamseq/meta
export utrbed=/crex/proj/sllstore2017018/private/project/Trans_mem/nextflow/assets/nf-core/gtx_update2019_roman.bed

module load bioinfo-tools Nextflow/20.10.0
export NXF_HOME=/crex/proj/sllstore2017018/private/project/Trans_mem/nextflow
export NXF_SINGULARITY_CACHEDIR=/crex/proj/sllstore2017018/private/project/Trans_mem/nextflow/singularity

nextflow run /crex/proj/sllstore2017018/private/project/Trans_mem/nextflow/assets/nf-core/slamseq/main.nf \
	-profile uppmax \
	--trim5 30 \
	--project snic2017-7-122 \
	--fasta /crex/data/igenomes/Saccharomyces_cerevisiae/UCSC/sacCer3/Sequence/WholeGenomeFasta/genome.fa \
	--bed $utrbed \
	--conversions 2 \
	--input $metadir/slamsample_meta.txt \
	--email_on_fail $myemail \
	--read_length 150 \
	--max_memory 120.GB \
	--max_time 24.h \
	--max_cpus 16 \
	--skip_deseq2 \
	--multimappers \
	-bg

# ============================================================
# Chunk: nextflow command to generate
# ============================================================

nextflow run /crex/proj/sllstore2017018/private/project/Trans_mem/nextflow/assets/nf-core/slamseq/main.nf \
	-profile uppmax \
	--trim5 30 --project snic2017-7-122 \
	--fasta /crex/data/igenomes/Saccharomyces_cerevisiae/UCSC/sacCer3/Sequence/WholeGenomeFasta/genome.fa \
	--bed /crex/proj/sllstore2017018/private/project/Trans_mem/nextflow/assets/nf-core/gtx_update2019_roman.bed \
	--conversions 2 \
	--input /home/binli/memory/slamseq/meta/slamsample_meta.txt \
	--read_length 150 \
	--max_memory 120.GB \
	--max_time 24.h \
	--max_cpus 16 \
	-bg

# ============================================================
# Chunk: fix the file name
# ============================================================

# on Mac
cd /Users/bingnanli/Downloads/slamseq/twoconversion/results/slamdunk/bam

cat renameslambam.txt | parallel -a - -j 4 -C "\t" mv {1} {2}
cat renameslambam.txt | parallel -a - -j 4 -C "\t" mv {1}.bai {2}.bai

# ============================================================
# Chunk: generate bigwig files strand specific
# ============================================================

cd /Users/bingnanli/Downloads/slamseq/twoconversion/results/slamdunk/bam

cat Slam_orfSizeFactors_deeptools.txt | parallel -j 2 --colsep '\t' -a - bamCoverage -bs=1 -p=2 --scaleFactor {2} --filterRNAstrand forward -b {1} -o ./slambw/{1.}.watson.bw

cat Slam_orfSizeFactors_deeptools.txt | parallel -j 2 --colsep '\t' -a - bamCoverage -bs=1 -p=2 --scaleFactor {2} --filterRNAstrand reverse -b {1} -o ./slambw/{1.}.crick.bw

# ============================================================
# Chunk: generate bigwig files strand specific
# ============================================================

cd /Users/bingnanli/Downloads/slamseq/twoconversion/results/slamdunk/bam

cat Slam_orfSizeFactors_deeptools_nascent.txt | parallel -j 2 --colsep '\t' -a - bamCoverage -bs=1 -p=2 --scaleFactor {2} --filterRNAstrand forward -b {1} -o ./slambw/{1.}.watson.bw

cat Slam_orfSizeFactors_deeptools_nascent.txt | parallel -j 2 --colsep '\t' -a - bamCoverage -bs=1 -p=2 --scaleFactor {2} --filterRNAstrand reverse -b {1} -o ./slambw/{1.}.crick.bw
