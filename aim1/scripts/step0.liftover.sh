#!/bin/bash
## lifting over /home/am4586/project_pi_ih233/am4586/final_project/gwas_ss/orig/scz.hg37.tsv to hg38 for harmonization

cd /home/am4586/project_pi_ih233/am4586/final_project/tools

# download liftover executable and make executable
wget http://hgdownload.soe.ucsc.edu/admin/exe/linux.x86_64/liftOver
chmod u+x liftOver

# download relevant chain files
wget ftp://hgdownload.soe.ucsc.edu/goldenPath/hg19/liftOver/hg19ToHg38.over.chain.gz
wget ftp://hgdownload.soe.ucsc.edu/goldenPath/hg38/liftOver/hg38ToHg19.over.chain.gz

# point to hg37 input file
in_file="/home/am4586/project_pi_ih233/am4586/final_project/gwas_ss/orig/scz.hg37.tsv"

# point to hg37 input file
out_file="/home/am4586/project_pi_ih233/am4586/final_project/gwas_ss/orig/scz.hg38.tsv"

# temporary "bed" file to be used as liftover input
in_bed="/home/am4586/project_pi_ih233/am4586/final_project/tools/scz.hg37.bed"

# out bed file
out_bed="/home/am4586/project_pi_ih233/am4586/final_project/tools/scz.hg38.bed"

# out unmapped file
out_unmapped="/home/am4586/project_pi_ih233/am4586/final_project/tools/scz.unmapped.tsv"

# formatting by adding "chr" prefix to chromosome column and making first two columns be hg37 position as per bed format, use last column containing line number to preserve as later merging key
awk -F "\t" -v OFS="\t" 'NR>1 {print "chr"$1, $3, $3, NR}' "${in_file}" > "${in_bed}"

# run liftover with chain file
./liftOver "${in_bed}" hg19ToHg38.over.chain.gz "${out_bed}" "${out_unmapped}"

# load python module
ml Python

python - "$in_file" "$out_bed" "$out_file" << 'EOF'

import sys
import pandas as pd

in_file = sys.argv[1]
out_bed = sys.argv[2]
out_file = sys.argv[3]

# only use columns with hg38 position and line number
bed_map = pd.read_csv(out_bed, sep="\t", usecols=[2,3], names=["hg38_pos", "ln"])

# add line number column to hg37 original data
hg37_data = pd.read_csv(in_file, sep="\t")
hg37_data["ln"] = range(2, len(hg37_data) + 2)

# perform inner merge on line number then drop column
fin = hg37_data.merge(bed_map, on="ln", how="inner").drop(columns=["ln"])

# write to output
fin.to_csv(out_file, sep="\t", index=False)
print("done")
EOF