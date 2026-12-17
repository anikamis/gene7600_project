#!/usr/bin/env python
# coding: utf-8

# In[11]:


import math
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
from pathlib import Path


# In[ ]:





# In[ ]:





# In[2]:


def expression_proportion(tpm_values):
    # sum of each row
    row_totals = tpm_values.sum(axis=1)

    # for each value, divide over total of row
    for column in list(tpm_values.columns):
        tpm_values[column] /= row_totals

    return tpm_values

def z_score(tpm_values):
    # mean of each row
    row_means = tpm_values.mean(axis=1)

    # standard deviation of each row
    row_sds = tpm_values.std(axis=1)
    
    # for each value, calc z-score as (val - mean)/sd
    for column in list(tpm_values.columns):
        tpm_values[column] = (tpm_values[column] - row_means) / row_sds

    return tpm_values


def z_score_transformed(tpm_values):
    # log transformation: convert values from raw TPM to log2(TPM + 1)
    tpm_values = tpm_values.map(lambda x: math.log2(x + 1))
    
    return z_score(tpm_values)


def tau(tpm_values):
    # for each row, get maximum value
    row_maxes = tpm_values.max(axis=1)

    # valid genes have no missing values and some nonzero expression
    valid = tpm_values.notna().all(axis=1) & (tpm_values.max(axis=1) > 0)

    # get name of tissue with highest tpm for each row (or several if tied)
    row_max_tissues = tpm_values.apply(
        lambda row: ", ".join(row.index[row.eq(row.max())]), axis=1).where(valid)

    # for each value, calc each tissues contribution to tau
    for column in list(tpm_values.columns):
        tpm_values[column] = 1 - (tpm_values[column] / row_maxes)

    # sum of each row
    row_sums = tpm_values.sum(axis=1)

    # get T number of tissues
    num_tissues = len(list(tpm_values.columns))

    # divide sums by T-1
    row_sums /= (num_tissues - 1)

    result = pd.DataFrame({
        "Tau": list(row_sums),
        "max_tissue": list(row_max_tissues)
    })

    return result


# dict mapping map of function to each predefined helper function
func_map = {
    "expression_proportion": expression_proportion,
    "z_score": z_score,
    "z_score_transformed": z_score_transformed,
    "tau": tau
}



# In[ ]:





# In[3]:


path="/home/am4586/project_pi_ih233/am4586/final_project/gtex"

traits = ["cad", "ckd", "scz", "t2d"]
kbs = [250, 1000]

for trait in traits:
    for kb in kbs:
        infile = f"{path}/{trait}.eur.kb_{kb}.annotated.lead.gtex.tsv"
        df = pd.read_csv(infile, sep="\t")
        
        # part of df that contains chr, start, variant, etc
        meta_info = df.iloc[:,:10] 
        
        for name, func in func_map.items():
            outfile = f"{path}/{trait}.eur.kb_{kb}.{name}_metric.tsv"
        
            # pass in part of df that contains actual tpm values
            tpm_values = func(df.iloc[:,10:])

            assert(len(meta_info) == len(tpm_values))
            # merge back togther 
            result = pd.concat([meta_info, tpm_values], axis=1).drop_duplicates(subset=["ensembl_id"])
            result.to_csv(outfile, sep="\t", index=False)
        


# In[ ]:





# In[4]:


## calculating above metrics for all protein-coding genes in gtex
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
gtex.insert(loc=2, column='ensembl_id', value=clean_ids(gtex["Name"]))

# read in gencode file, extract cleaned ensembl id
gencode_file = "/home/am4586/project_pi_ih233/am4586/final_project/annotation/protein_coding.genes.gtf"
gencode = pd.read_csv(gencode_file, sep="\t", usecols=[8], names=["metadata"])
gencode["Name"] = gencode["metadata"].apply(lambda x: x.split("\"")[1])
gencode["ensembl_id"] = clean_ids(gencode["Name"])

# subset gtex to only protein-coding genes
gtex = gtex.merge(gencode[["ensembl_id"]], how="inner")

# part of df that contains chr, start, variant, etc
meta_info = gtex.iloc[:,:3] 

for name, func in func_map.items():
    outfile = f"{path}/all_genes.eur.{name}_metric.tsv"

    # pass in part of df that contains actual tpm values
    tpm_values = func(gtex.iloc[:,3:])

    assert(len(meta_info) == len(tpm_values))
    # merge back togther 
    result = pd.concat([meta_info, tpm_values], axis=1).drop_duplicates(subset=["ensembl_id"])
    result.to_csv(outfile, sep="\t", index=False)
        


# In[ ]:





# In[ ]:





# In[10]:


# plotting code to generate heatmaps

def plot_heatmaps(path, metrics):

    path = Path(path)

    outdir = path / "heatmaps"
    outdir.mkdir(exist_ok=True)

    traits = ["cad", "ckd", "scz", "t2d"]
    kbs = [250, 1000]

    sns.set_theme(style="white")

    # Establish reference gene ordering using expression proportion for each trait and clumping window
    gene_orders = {}
    tissues = None

    for kb in kbs:
        for trait in traits:

            infile = path / (
                f"{trait}.eur.kb_{kb}.expression_proportion_metric.tsv"
            )

            df = pd.read_csv(infile, sep="\t")

            # First 10 columns contain metadata
            tissue_columns = df.columns[10:]

            # Establish consistent tissue ordering
            if tissues is None:
                tissues = tissue_columns

            if set(tissue_columns) != set(tissues):
                raise ValueError(f"Inconsistent tissues in {infile}")

            # Keep one row per gene
            df = df.drop_duplicates(subset=["ensembl_id"])

            matrix = df.set_index("ensembl_id")[tissues]
            matrix = matrix.apply(pd.to_numeric, errors="raise")
            matrix = matrix.replace([np.inf, -np.inf], np.nan)
            matrix = matrix.dropna(how="all")

            # Identify tissue with highest expression proportion
            max_tissue = matrix.fillna(-np.inf).to_numpy().argmax(axis=1)

            # Identify magnitude of highest expression proportion
            max_score = matrix.max(axis=1).to_numpy()

            # Sort by tissue, then descending maximum proportion
            order = np.lexsort((-max_score, max_tissue))

            # Store ordered gene IDs
            gene_orders[(kb, trait)] = matrix.index[order]

    # Generate heatmaps for each metric
    for metric, settings in metrics.items():

        matrices = {}

        is_tau = metric.lower() == "tau"

        # Load all eight files for this metric
        for kb in kbs:
            for trait in traits:

                infile = path / f"{trait}.eur.kb_{kb}.{metric}_metric.tsv"

                df = pd.read_csv(infile, sep="\t")

                # Keep one row per gene
                df = df.drop_duplicates(subset=["ensembl_id"])

                # Construct Tau gene x tissue matrix
                if is_tau:

                    df = df.set_index("ensembl_id")

                    # Create empty matrix with all GTEx tissues
                    matrix = pd.DataFrame(
                        np.nan,
                        index=df.index,
                        columns=tissues,
                        dtype=float
                    )

                    # Assign Tau to all maximum-expression tissues
                    for gene, row in df.iterrows():

                        if pd.isna(row["max_tissue"]) or pd.isna(row["Tau"]):
                            continue

                        # Split comma-separated tissues
                        # and remove surrounding whitespace
                        max_tissues = [
                            tissue.strip()
                            for tissue in str(row["max_tissue"]).split(",")
                        ]

                        # Assign the same Tau score to every tied tissue
                        for tissue in max_tissues:

                            if tissue not in tissues:
                                raise ValueError(
                                    f"Unrecognized tissue '{tissue}' "
                                    f"in {infile}"
                                )

                            matrix.at[gene, tissue] = float(row["Tau"])

                # Other tissue-specific metrics
                else:

                    if set(df.columns[10:]) != set(tissues):
                        raise ValueError(f"Inconsistent tissues in {infile}")

                    matrix = df.set_index("ensembl_id")[tissues]

                    matrix = matrix.apply(
                        pd.to_numeric,
                        errors="raise"
                    )

                matrix = matrix.replace([np.inf, -np.inf], np.nan)

                # Preserve expression-proportion gene ordering
                # across all four metrics
                matrix = matrix.reindex(gene_orders[(kb, trait)])

                matrices[(kb, trait)] = matrix


        # Shared color scale across traits and clumping windows
        all_values = np.concatenate([
            matrix.to_numpy().flatten()
            for matrix in matrices.values()
        ])

        all_values = all_values[np.isfinite(all_values)]

        if len(all_values) == 0:
            raise ValueError(f"No valid scores for {metric}")

        if is_tau:

            # Tau has a fixed theoretical range of 0 to 1
            vmin = 0
            vmax = 1

        elif settings["centered"]:

            limit = np.percentile(np.abs(all_values), 99)
            vmin = -limit
            vmax = limit

        else:

            vmin = 0
            vmax = np.percentile(all_values, 99)

        # ---------------------------------------------------
        # Create one four-panel figure per clumping window
        # ---------------------------------------------------

        for kb in kbs:

            fig, axes = plt.subplots(
                2, 2,
                figsize=(24, 24),
                sharex=False,
                sharey=False,
                constrained_layout=True
            )

            for i, trait in enumerate(traits):

                ax = axes.flat[i]
                matrix = matrices[(kb, trait)]

                # White background for unassigned Tau cells
                if is_tau:
                    ax.set_facecolor("white")
                else:
                    ax.set_facecolor("lightgray")

                sns.heatmap(
                    matrix,
                    ax=ax,
                    cmap=settings["cmap"],
                    vmin=vmin,
                    vmax=vmax,
                    center=0 if settings["centered"] else None,
                    mask=matrix.isna(),
                    xticklabels=False,
                    yticklabels=False,
                    linewidths=0,
                    rasterized=True,
                    cbar=False
                )

                # Display tissue labels on all four panels
                ax.set_xticks(np.arange(len(tissues)) + 0.5)

                ax.set_xticklabels(
                    tissues,
                    rotation=90,
                    ha="center",
                    fontsize=8
                )

                ax.tick_params(
                    axis="x",
                    bottom=True,
                    labelbottom=True,
                    labelsize=8
                )

                ax.xaxis.set_visible(True)

                # Subplot title
                ax.set_title(
                    f"{chr(65+i)}. {trait.upper()} (n = {len(matrix)})",
                    fontsize=17,
                    fontweight="bold",
                    pad=12
                )

                ax.set_ylabel("Candidate genes", fontsize=13)
                ax.set_xlabel("")

            # Shared colorbar
            if is_tau:
                extend = "neither"
            elif settings["centered"]:
                extend = "both"
            else:
                extend = "max"

            cbar = fig.colorbar(
                axes.flat[0].collections[0],
                ax=axes.ravel().tolist(),
                shrink=0.65,
                pad=0.02,
                extend=extend
            )

            cbar.set_label(settings["label"], fontsize=14)

            # Overall figure title
            fig.suptitle(
                f"{settings['label']} across GTEx tissues "
                f"({kb} kb clumping window)",
                fontsize=22,
                fontweight="bold"
            )

            # Save figures
            outfile = outdir / f"{metric}.kb_{kb}.heatmap"

            fig.savefig(
                f"{outfile}.png",
                dpi=300,
                bbox_inches="tight"
            )

            fig.savefig(
                f"{outfile}.pdf",
                bbox_inches="tight"
            )

            plt.close(fig)

            print(f"Saved {outfile}")


# Configuration
path = "/home/am4586/project_pi_ih233/am4586/final_project/gtex"

metrics = {
    "expression_proportion": {
        "label": "Expression proportion",
        "cmap": "viridis",
        "centered": False
    },
    "z_score": {
        "label": "Z-score",
        "cmap": "RdBu_r",
        "centered": True
    },
    "z_score_transformed": {
        "label": "Z-score of log₂(TPM + 1)",
        "cmap": "RdBu_r",
        "centered": True
    },
    "tau": {
        "label": "Tau (τ)",
        "cmap": "YlOrRd",
        "centered": False
    }
}

plot_heatmaps(path, metrics)


# In[ ]:




