#!/bin/bash

cd /home/am4586/project_pi_ih233/am4586/final_project/reference_panel

# load plink2 module
ml PLINK2

# download .pgen file and decompress
wget -O "/home/am4586/project_pi_ih233/am4586/final_project/reference_panel/all_hg38.pgen.zst" https://www.dropbox.com/s/j72j6uciq5zuzii/all_hg38.pgen.zst?dl=1
plink2 --zst-decompress all_hg38.pgen.zst > all_hg38.pgen

# download .pvar file and decompress
wget -O "/home/am4586/project_pi_ih233/am4586/final_project/reference_panel/all_hg38.pvar.zst" https://www.dropbox.com/s/vx09262b4k1kszy/all_hg38.pvar.zst?dl=1
plink2 --zst-decompress all_hg38.pvar.zst > all_hg38.pvar

# download .psam file
wget -O "/home/am4586/project_pi_ih233/am4586/final_project/reference_panel/all_hg38.psam" https://www.dropbox.com/scl/fi/u5udzzaibgyvxzfnjcvjc/hg38_corrected.psam?rlkey=oecjnk4vmbhc8b1p202l0ih4x&dl=1

# extract european samples
awk -F "\t" '$5 == "EUR" {print $1}' all_hg38.psam > eur_samples.txt

# create new bed/bim/fam fileset containing only eur samples
plink2 --pfile all_hg38 --keep eur_samples.txt --maf 0.01 --max-alleles 2 --make-bed --out EUR_hg38

# modify format of gwas sumstats to be compatible for plink input
for trait in cad scz ckd t2d ; 
do
    infile="/home/am4586/project_pi_ih233/am4586/final_project/gwas_ss/harmonized/${trait}.harmonized.hg38.tsv"
    outfile="/home/am4586/project_pi_ih233/am4586/final_project/gwas_ss/harmonized/${trait}.harmonized.hg38.plink_sumstats.tsv"

    echo -e "SNP\tP" > "${outfile}"
    # create two versions of variant ids: chr:pos:effect:other and chr:pos:other:alt, since they are not harmonized on ref/alt
    awk -F "\t" -v OFS="\t" 'NR>1 {print $1":"$2":"$3":"$4,$7"\n"$1":"$2":"$4":"$3,$7}' "${infile}" >> "${outfile}"

done

# run clumping with plink, kb = 250 and kb=1000
for trait in cad scz ckd t2d ; 
do

    for kb in 250 1000 ;
    do
        plink2 --bfile "/home/am4586/project_pi_ih233/am4586/final_project/reference_panel/EUR_hg38" \
        --clump "/home/am4586/project_pi_ih233/am4586/final_project/gwas_ss/harmonized/${trait}.harmonized.hg38.plink_sumstats.tsv" \
        --clump-snp-field SNP --clump-field P \
        --clump-p1 5e-8 --clump-p2 1e-5 --clump-r2 0.1 --clump-kb $kb \
        --out "/home/am4586/project_pi_ih233/am4586/final_project/clumping/${trait}.eur.kb_${kb}.clump"
    done

done