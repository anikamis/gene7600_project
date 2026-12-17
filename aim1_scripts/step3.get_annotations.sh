#!/bin/bash

# load bedtools
ml BEDTools

cd /home/am4586/project_pi_ih233/am4586/final_project/annotation

# download gencode hg38 annotation and unzip
wget https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_26/gencode.v26.annotation.gtf.gz
gzip -d gencode.v26.annotation.gtf.gz

# only extract gene features from annotation based on column three
tail -n +6 gencode.v26.annotation.gtf | awk -F "\t" -v OFS="\t" '$3 == "gene"' > genes.gtf

# only extract protein coding genes based on gene_type in column nine
awk -F "\t" -v OFS="\t" '$9 ~ /gene_type "protein_coding"/'  genes.gtf > protein_coding.genes.gtf

# convert gtf to bed file with columns chromosome, start, end, gene_id, gene_name
awk -F "\t" -v OFS="\t" '{split($9,x,"\""); print $1,$4,$5,x[2],x[6]}' protein_coding.genes.gtf > protein_coding.genes.bed


# convert lead loci identified by clumping into bed files with columns chr, start, end, variant_id
for trait in cad scz ckd t2d ; 
do

    for kb in 250 1000 ;
    do

        infile="/home/am4586/project_pi_ih233/am4586/final_project/clumping/${trait}.eur.kb_${kb}.clump.clumps"
        outfile="/home/am4586/project_pi_ih233/am4586/final_project/annotation/${trait}.eur.kb_${kb}.bed"

        awk -F "\t" -v OFS="\t" 'NR>1 {print "chr"$1,$2,$2 + 1,$3}' $infile > $outfile
    done

done

# run bedtools to identify overlap between lead snps and gencode annotated genes
for trait in cad scz ckd t2d ; 
do

    for kb in 250 1000 ;
    do

        lead_snps_file="/home/am4586/project_pi_ih233/am4586/final_project/annotation/${trait}.eur.kb_${kb}.bed"
        annotation_file="/home/am4586/project_pi_ih233/am4586/final_project/annotation/protein_coding.genes.bed"
        
        outfile="/home/am4586/project_pi_ih233/am4586/final_project/annotation/${trait}.eur.kb_${kb}.annotated.bed"

        bedtools window -a ${lead_snps_file} -b ${annotation_file} -w 50000 > $outfile

    done

done

