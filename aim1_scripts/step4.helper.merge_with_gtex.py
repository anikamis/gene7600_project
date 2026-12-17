import sys
import pandas as pd
import numpy as np

traits = ["cad", "scz", "ckd", "t2d"]
kbs = [1000, 250]

# strip version numbers from ensemble gene id for merging consistency
def clean_ids(series):
    return (
        series.astype("string")
        .str.strip()
        .str.replace(r"\.\d+$", "", regex=True)
    )

# read in downloaded gtex tpm file
gtex_file = "/home/am4586/project_pi_ih233/am4586/final_project/gtex/GTEx_Analysis_2025-08-22_v11_RNASeQCv2.4.3_gene_median_tpm.gct"
gtex = pd.read_csv(gtex_file, sep="\t", skiprows=2)

# clean ids in gtex file
gtex["ensembl_id"] = clean_ids(gtex["Name"])

# for each annotated bed file, inner merge with gtex file
for trait in traits:
    for kb in kbs:
        infile=f"/home/am4586/project_pi_ih233/am4586/final_project/annotation/{trait}.eur.kb_{kb}.annotated.bed"
        outfile=f"/home/am4586/project_pi_ih233/am4586/final_project/gtex/{trait}.eur.kb_{kb}.annotated.lead.gtex.tsv"

        # read in annotated bed
        df = pd.read_csv(infile, sep="\t", names=["chr", "start", "end", "variant", "chr2", "gene_start", "gene_end", "Name", "gene_name"]).drop(columns=["end", "chr2"])
        # clean up ids
        df["ensembl_id"] = clean_ids(df["Name"])

        # merge on cleaned up column between btoh dfs
        df = df.merge(gtex, how="inner", on="ensembl_id")
        
        # write output to tsv
        df.to_csv(outfile, sep="\t", index=False)