# ============================================================
# Chunk: extract nascent reads into a new file
# ============================================================

import os
import glob

os.chdir("/Users/bingnanli/Downloads/slamseq/twoconversion/results/slamdunk/bam/")

bamfiles = glob.glob("*.bam")


def takenascent(self):
    infile = pysam.AlignmentFile(self, "rb")
    out = os.path.splitext(self)[0] + "_nascent.bam"
    outfile = pysam.AlignmentFile(out, "wb", template=infile)
    for read in infile.fetch():
        if read.get_tag("TC:i") > 1:
            outfile.write(read)
    outfile.close()
    infile.close()


for file in bamfiles:
    takenascent(file)

for file in bamfiles:
    pysam.index(os.path.splitext(file)[0] + "_nascent.bam")
