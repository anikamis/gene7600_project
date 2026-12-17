import math
import pandas as pd
import numpy as np

# lambda function to find input file
find_infile = lambda condition: f"/home/am4586/project_pi_ih233/am4586/final_project/gwas_ss/orig/{condition}.hg38.tsv"

# lambda function to find output file
find_outfile = lambda condition: f"/home/am4586/project_pi_ih233/am4586/final_project/gwas_ss/harmonized/{condition}.harmonized.hg38.tsv"

# corresponding input column names
condition_source_column_names = dict({"cad":['hm_chrom', 'hm_pos', 'hm_effect_allele', 'hm_other_allele', 'hm_beta', 'standard_error', 'p_value', 'hm_effect_allele_frequency'],
"ckd":['chromosome', 'base_pair_location', 'effect_allele', 'other_allele', 'beta', 'se', 'p_value', 'effect_allele_frequency'],
"t2d":['Chromsome', 'Position', 'EffectAllele', 'NonEffectAllele', 'Beta', 'SE', 'Pval', 'EAF'],
"scz":['CHROM', 'hg38_pos', 'A1', 'A2', 'BETA', 'SE', 'PVAL', 'effect_allele_frequency']})

# what all the column names should be in harmonized output file
dest_column_names = ['chr', 'pos', 'effect_allele', 'other_allele', 'beta', 'se', 'pval', 'effect_allele_freq']

for condition, source_column_names in condition_source_column_names.items():
    # read in original stats file
    df = pd.read_csv(find_infile(condition), sep="\t")

    # need to calculate beta and se from odds ratio and confidence interval
    if condition == "ckd":
        # calculate beta by taking natural log of odds ratio 
        df["beta"] = df["odds_ratio"].apply(lambda odds_ratio: math.log(odds_ratio))
        
        # calculate standard error of beta from 95% confidence interval of odds ratio: se = (ln(ci upper) - ln(ci lower)) % 3.92
        df["se"] = df.apply(lambda row: ((math.log(row["ci_upper"]) - math.log(row["ci_lower"]))/3.92), axis=1)
        
    # need to calculate effect allele frequency from stratified case/control stats
    elif condition == "scz":
        num_a1_in_cases = df["FCAS"] * df["NCAS"]
        num_a1_in_controls = df["FCON"] * df["NCON"]
        total_people = df["NCAS"] + df["NCON"]
        total_num_a1 = num_a1_in_cases + num_a1_in_controls
        df["effect_allele_frequency"] = total_num_a1 / total_people

    column_rename_map = dict(zip(source_column_names, dest_column_names))
    
    # subset df to only those columns
    df = df[list(column_rename_map.keys())]

    # rename columns of interest according to defined map
    df = df.rename(columns=column_rename_map)

    # drop any rows with na/infinite/none values
    df = df.replace([np.inf, -np.inf], np.nan).dropna()

    # set datatypes of all columns to ensure consistency
    df = df.astype({
        'chr': 'int64',
        'pos': 'int64',
        'effect_allele': 'str',
        'other_allele': 'str',
        'beta': 'float64',
        'se': 'float64',
        'pval': 'float64',
        'effect_allele_freq': 'float64'
    })

    # write to output file
    df.to_csv(find_outfile(condition), sep="\t", index=False)

    print(f"finished harmonizing {condition} gwas file!")