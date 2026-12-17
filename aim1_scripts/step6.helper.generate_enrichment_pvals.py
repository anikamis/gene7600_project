#!/usr/bin/env python
# coding: utf-8

# In[9]:


# !pip install statsmodels
import math
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
from pathlib import Path
from statsmodels.stats.multitest import multipletests


# In[ ]:





# In[ ]:





# In[ ]:





# In[ ]:





# In[20]:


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
gtex.to_csv("/home/am4586/project_pi_ih233/am4586/final_project/gtex/all_genes.eur.raw_tpm_values.tsv", sep="\t", index=False)


# In[10]:


# # compute mean TPM of each gene across tissues
# gtex["mean_expression"] = gtex.mean(axis=1, numeric_only=True)

# # cut into deciles based on mean expression
# expression_bins = pd.qcut(
#     gtex["mean_expression"],
#     q=10,
#     labels=False,
#     duplicates="drop"
# )


# In[14]:


# trait = "cad"
# kb = 1000

# # get ids of candidate genes for trait for kb
# infile = f"/home/am4586/project_pi_ih233/am4586/final_project/gtex/{trait}.eur.kb_{kb}.annotated.lead.gtex.tsv"
# candidate_ids = pd.read_csv(infile, sep="\t")[["ensembl_id"]]

# # Exclude candidate genes from the background pool
# background_ids = gtex[~(gtex["ensembl_id"].isin(candidate_ids))]

# # Count candidate genes in each expression bin
#     candidate_counts = (
#         expression_bins.loc[candidate_ids]
#         .value_counts()
#         .sort_index()
#     )


# In[ ]:





# In[21]:


path = Path(
    "/home/am4586/project_pi_ih233/am4586/final_project/gtex"
)

outdir = path / "enrichment"
outdir.mkdir(exist_ok=True)

traits = ["cad", "ckd", "scz", "t2d"]

kbs = [250, 1000]

metrics = [
    "expression_proportion",
    "z_score",
    "z_score_transformed",
    "tau"
]

n_sets = 1000
n_bins = 10
seed = 42

rng = np.random.default_rng(seed)


# In[ ]:





# In[22]:


# Read TSV files and prepare Ensembl gene IDs
def read_gene_file(infile):

    df = pd.read_csv(infile, sep="\t")

    # Remove Ensembl version suffixes
    df["ensembl_id"] = (
        df["ensembl_id"]
        .astype("string")
        .str.strip()
        .str.replace(r"\.\d+$", "", regex=True)
    )

    # Remove missing gene IDs
    df = df.dropna(subset=["ensembl_id"])

    # Keep one row per gene
    df = df.drop_duplicates(subset=["ensembl_id"])

    # Temporarily use Ensembl IDs as the index
    df = df.set_index("ensembl_id")

    return df


# Identify tissue columns

# Use one candidate metric file to identify tissue names
# First 10 columns contain metadata
reference_file = (
    path / "cad.eur.kb_250.expression_proportion_metric.tsv"
)

reference_df = pd.read_csv(
    reference_file,
    sep="\t",
    nrows=0
)

tissues = reference_df.columns[10:].tolist()

print("Number of tissues:", len(tissues))
print("Tissues:", tissues)


# Read raw TPM values for all protein-coding GTEx genes
raw_tpm_file = path / "all_genes.eur.raw_tpm_values.tsv"

raw_tpm = read_gene_file(raw_tpm_file)

# Select only tissue expression columns
raw_tpm = raw_tpm[tissues].apply(
    pd.to_numeric,
    errors="raise"
)

raw_tpm = raw_tpm.replace(
    [np.inf, -np.inf],
    np.nan
)

print("Total GTEx genes:", len(raw_tpm))




# In[23]:


# Read precomputed metrics for all protein-coding genes

all_gene_metrics = {}

for metric in metrics:

    infile = path / f"all_genes.eur.{metric}_metric.tsv"

    df = read_gene_file(infile)

    # Tau has one score per gene
    if metric == "tau":

        matrix = df[["Tau"]].copy()

    # Other metrics have one score per gene per tissue
    else:

        matrix = df[tissues].copy()

    matrix = matrix.apply(
        pd.to_numeric,
        errors="raise"
    )

    matrix = matrix.replace(
        [np.inf, -np.inf],
        np.nan
    )

    all_gene_metrics[metric] = matrix

    print(
        f"{metric}: {len(matrix)} genome-wide genes"
    )


# Establish common eligible background population

# Require complete raw TPM measurements
# and nonzero expression in at least one tissue
valid = (
    raw_tpm.notna().all(axis=1)
    & (raw_tpm.max(axis=1) > 0)
)

eligible_genes = raw_tpm.index[valid]

# Require valid precomputed scores for all four metrics
# so the same genes can be used across metrics
for metric in metrics:

    matrix = all_gene_metrics[metric]

    valid_metric_genes = matrix.index[
        matrix.notna().all(axis=1)
    ]

    eligible_genes = eligible_genes.intersection(
        valid_metric_genes
    )

# Restrict raw TPM values to eligible genes
raw_tpm = raw_tpm.loc[eligible_genes]

# Restrict all precomputed metrics to eligible genes
for metric in metrics:

    all_gene_metrics[metric] = (
        all_gene_metrics[metric].loc[eligible_genes]
    )

print("Eligible GTEx genes:", len(eligible_genes))


# Calculate mean raw TPM across tissues for matching
mean_expression = raw_tpm.mean(axis=1)

# Assign genes to expression deciles
expression_bins = pd.qcut(
    mean_expression,
    q=n_bins,
    labels=False,
    duplicates="drop"
)

print("\nNumber of genes per expression bin:")

print(
    expression_bins.value_counts().sort_index()
)





# In[24]:


# Generate expression-matched random background gene sets
def generate_background_sets(
    candidate_ids,
    expression_bins,
    n_sets,
    rng
):

    # Count candidate genes in each expression bin
    candidate_counts = (
        expression_bins.loc[candidate_ids]
        .value_counts()
        .sort_index()
    )

    # Exclude candidate genes from background pool
    background_bins = expression_bins.drop(
        index=candidate_ids
    )

    # Identify eligible background genes in each bin
    pools = {}

    for bin_id, count in candidate_counts.items():

        pool = background_bins[
            background_bins == bin_id
        ].index.to_numpy()

        if len(pool) < count:

            raise ValueError(
                f"Insufficient background genes in bin {bin_id}. "
                f"Need {count}, available {len(pool)}."
            )

        pools[bin_id] = pool

    # Generate matched background sets
    background_sets = []

    for _ in range(n_sets):

        sampled_genes = []

        for bin_id, count in candidate_counts.items():

            # Randomly sample without replacement
            selected = rng.choice(
                pools[bin_id],
                size=count,
                replace=False
            )

            sampled_genes.extend(selected)

        background_sets.append(sampled_genes)

    # Confirm all sets have the same size as the candidate set
    assert all(
        len(gene_set) == len(candidate_ids)
        for gene_set in background_sets
    )

    return background_sets


# Calculate empirical enrichment p-values
def calculate_enrichment(
    candidate_matrix,
    background_matrix,
    background_sets
):

    # Calculate observed mean specificity across candidate genes
    observed_mean = candidate_matrix.mean(axis=0)

    # Store mean scores for each random gene set
    background_means = []

    for gene_set in background_sets:

        # Retrieve PRECOMPUTED specificity scores
        sampled_matrix = background_matrix.loc[gene_set]

        # Calculate mean across sampled genes
        sampled_mean = sampled_matrix.mean(axis=0)

        background_means.append(sampled_mean)

    background_means = pd.DataFrame(background_means)

    # Confirm all means are defined
    if (
        observed_mean.isna().any()
        or background_means.isna().any().any()
    ):
        raise ValueError(
            "Missing observed or background means."
        )

    # Number of random sets with scores greater than
    # or equal to the observed mean
    n_greater_equal = (
        background_means >= observed_mean
    ).sum(axis=0)

    # One-sided empirical p-value
    empirical_p = (
        (n_greater_equal + 1)
        / (len(background_sets) + 1)
    )

    # Summarize enrichment results
    results = pd.DataFrame({

        "observed_mean": observed_mean,

        "background_mean": background_means.mean(axis=0),

        "difference": (
            observed_mean
            - background_means.mean(axis=0)
        ),

        "background_sd": background_means.std(axis=0),

        "null_p025": background_means.quantile(0.025),

        "null_p975": background_means.quantile(0.975),

        "n_greater_equal": n_greater_equal,

        "empirical_p": empirical_p

    })

    results.index.name = "tissue"

    results = results.reset_index()

    return results, background_means


# In[25]:


# Run enrichment analysis for every trait and kb
all_results = []
qc_results = []
bin_results = []

for trait in traits:

    for kb in kbs:

        print(f"\nProcessing {trait.upper()}, {kb} kb")

        prefix = f"{trait}.eur.kb_{kb}"

        # Read candidate gene metric files
        candidate_metrics = {}

        for metric in metrics:

            infile = path / (
                f"{prefix}.{metric}_metric.tsv"
            )

            df = read_gene_file(infile)

            if metric == "tau":

                matrix = df[["Tau"]].copy()

            else:

                matrix = df[tissues].copy()

            matrix = matrix.apply(
                pd.to_numeric,
                errors="raise"
            )

            matrix = matrix.replace(
                [np.inf, -np.inf],
                np.nan
            )

            candidate_metrics[metric] = matrix

        # Identify common candidate genes across all metrics

        # Record all original candidate gene IDs
        original_ids = candidate_metrics[
            "expression_proportion"
        ].index

        # Include IDs from any other candidate metric file
        for metric in metrics:

            original_ids = original_ids.union(
                candidate_metrics[metric].index
            )

        # Restrict to eligible genome-wide genes
        candidate_ids = eligible_genes.intersection(
            original_ids
        )

        # Require valid scores across all four metrics
        for metric in metrics:

            matrix = candidate_metrics[metric]

            valid_ids = matrix.index[
                matrix.notna().all(axis=1)
            ]

            candidate_ids = candidate_ids.intersection(
                valid_ids
            )

        if len(candidate_ids) == 0:

            raise ValueError(
                f"No eligible candidate genes for {prefix}"
            )

        print("Original candidate genes:", len(original_ids))
        print("Eligible candidate genes:", len(candidate_ids))

        # Keep identical candidate genes across metrics
        for metric in metrics:

            candidate_metrics[metric] = (
                candidate_metrics[metric].loc[candidate_ids]
            )

            # Verify candidate and genome-wide scores agree
            candidate_values = candidate_metrics[metric].to_numpy()

            genome_values = (
                all_gene_metrics[metric]
                .loc[candidate_ids]
                .to_numpy()
            )

            if not np.allclose(
                candidate_values,
                genome_values,
                rtol=1e-5,
                atol=1e-8
            ):

                raise ValueError(
                    f"Candidate and genome-wide scores disagree "
                    f"for {prefix}, {metric}. Check that both "
                    f"files used identical metric calculations."
                )

        # Generate 1,000 matched background sets

        # Exclude all original candidate IDs from controls,
        # including any candidates excluded during filtering

        excluded_candidates = original_ids.difference(
            candidate_ids
        )

        matching_bins = expression_bins.drop(
            index=excluded_candidates,
            errors="ignore"
        )

        background_sets = generate_background_sets(
            candidate_ids=candidate_ids,
            expression_bins=matching_bins,
            n_sets=n_sets,
            rng=rng
        )

        print(
            f"Generated {len(background_sets)} background sets "
            f"of {len(candidate_ids)} genes each."
        )

        # Save background gene IDs
        background_df = pd.DataFrame(background_sets)

        background_df.index += 1

        background_df.index.name = "set_id"

        background_df.to_csv(
            outdir / f"{prefix}.background_genes.tsv.gz",
            sep="\t",
            compression="gzip"
        )

        # Check expression matching
        candidate_mean_tpm = (
            mean_expression.loc[candidate_ids].mean()
        )

        background_mean_tpms = [
            mean_expression.loc[gene_set].mean()
            for gene_set in background_sets
        ]

        qc_results.append({

            "trait": trait,

            "kb": kb,

            "original_candidate_genes": len(original_ids),

            "eligible_candidate_genes": len(candidate_ids),

            "excluded_candidate_genes": (
                len(original_ids) - len(candidate_ids)
            ),

            "eligible_background_genes": (
                len(matching_bins) - len(candidate_ids)
            ),

            "candidate_mean_tpm": candidate_mean_tpm,

            "background_mean_tpm": np.mean(
                background_mean_tpms
            ),

            "background_tpm_sd": np.std(
                background_mean_tpms,
                ddof=1
            ),

            "n_sets": n_sets

        })

        # Record candidate and background bin counts
        candidate_counts = (
            expression_bins.loc[candidate_ids]
            .value_counts()
            .sort_index()
        )

        background_pool = matching_bins.drop(
            index=candidate_ids
        )

        for bin_id, count in candidate_counts.items():

            bin_results.append({

                "trait": trait,

                "kb": kb,

                "expression_bin": bin_id,

                "candidate_genes": count,

                "sampled_per_set": count,

                "available_background_genes": (
                    background_pool == bin_id
                ).sum()

            })

        # Run enrichment for each precomputed metric
        for metric in metrics:

            print(f"Calculating enrichment for {metric}")

            candidate_matrix = candidate_metrics[metric]

            background_matrix = all_gene_metrics[metric]

            # Reuse the same background sets for all metrics
            results, background_means = calculate_enrichment(
                candidate_matrix=candidate_matrix,
                background_matrix=background_matrix,
                background_sets=background_sets
            )

            # Tau has one overall score per gene
            if metric == "tau":

                results["tissue"] = "overall"

            # Add metadata
            results.insert(0, "trait", trait)
            results.insert(1, "kb", kb)
            results.insert(2, "metric", metric)

            results["n_genes"] = len(candidate_ids)

            results["n_sets"] = n_sets

            all_results.append(results)

            # Save background means for plotting
            background_means.index += 1

            background_means.index.name = "set_id"

            background_means.to_csv(
                outdir / (
                    f"{prefix}.{metric}.background_means.tsv.gz"
                ),
                sep="\t",
                compression="gzip"
            )


# Combine all enrichment results
all_results = pd.concat(
    all_results,
    ignore_index=True
)


# Benjamini-Hochberg multiple testing correction

# Correct across all trait-tissue pairs separately
# for each metric and clumping window

all_results["adjusted_p"] = (
    all_results
    .groupby(["metric", "kb"])["empirical_p"]
    .transform(
        lambda p: multipletests(
            p,
            method="fdr_bh"
        )[1]
    )
)

# Identify significant enrichment
all_results["significant"] = (
    (all_results["adjusted_p"] < 0.05)
    & (all_results["difference"] > 0)
)


# Save combined enrichment results
all_results = all_results.sort_values(
    ["trait", "kb", "metric", "empirical_p"]
)

all_results.to_csv(
    outdir / "enrichment_results.tsv",
    sep="\t",
    index=False
)


# Save significant enrichment results separately
significant_results = all_results[
    all_results["significant"]
]

significant_results.to_csv(
    outdir / "significant_enrichment_results.tsv",
    sep="\t",
    index=False
)


# Save gene counts and expression-matching diagnostics
qc_df = pd.DataFrame(qc_results)

qc_df.to_csv(
    outdir / "gene_counts_and_matching.tsv",
    sep="\t",
    index=False
)

bin_df = pd.DataFrame(bin_results)

bin_df.to_csv(
    outdir / "expression_bins.tsv",
    sep="\t",
    index=False
)



# In[26]:


# Print summary
print("\nEnrichment analysis complete.")

print("Total enrichment tests:", len(all_results))

print(
    "Significant enrichment tests:",
    len(significant_results)
)

print("\nGene counts and expression matching:")

print(qc_df.to_string(index=False))

print("\nSignificant results:")

print(
    significant_results[
        [
            "trait",
            "kb",
            "metric",
            "tissue",
            "observed_mean",
            "background_mean",
            "difference",
            "empirical_p",
            "adjusted_p"
        ]
    ].to_string(index=False)
)

print(f"\nResults saved to {outdir}")


# In[46]:


# Path to enrichment results
path = Path("/home/am4586/project_pi_ih233/am4586/final_project/gtex/enrichment")

# Reload enrichment results
df = pd.read_csv(
    f"{path}/enrichment_results.tsv",
    sep="\t"
)

metric_labels = {
    "expression_proportion": "Expression Proportion",
    "z_score": "Z-score",
    "z_score_transformed": "Log-transformed Z-score",
    "tau": "Tau"
}

# Generate background distribution figures
for metric, label in metric_labels.items():
    plot_background_distributions(df, metric, label)
    

# Define tissues of interest (primary hypothesized tissues per trait)
priority_tissues = {
    "cad": "Artery_Coronary",
    "ckd": "Kidney_Cortex",
    "scz": "Brain_Cortex",
    "t2d": "Pancreas"
}

metric_labels = {
    "expression_proportion": "Expression Proportion",
    "z_score": "Z-score",
    "z_score_transformed": "Log-transformed Z-score",
    "tau": "Tau"
}

# Plot background distributions
def plot_background_distributions(df, metric, label):

    fig, axes = plt.subplots(
        4, 2,
        figsize=(15, 18),
        constrained_layout=True,
        sharex="row"
    )

    for i, trait in enumerate(traits):

        for j, kb in enumerate(kbs):

            ax = axes[i, j]

            prefix = f"{trait}.eur.kb_{kb}"

            # Read precomputed background means
            infile = path / (
                f"{prefix}.{metric}.background_means.tsv.gz"
            )

            background = pd.read_csv(
                infile,
                sep="\t",
                index_col=0
            )

            # Tau has no individual tissue assignment
            if metric == "tau":

                tissue = "overall"
                background_column = "Tau"

            else:

                tissue = priority_tissues[trait]
                background_column = tissue

            # Check tissue exists
            if background_column not in background.columns:

                raise ValueError(
                    f"{background_column} not found in "
                    f"{infile.name}"
                )

            background_values = (
                background[background_column].dropna()
            )

            # Retrieve corresponding enrichment results
            result = df[
                (df["trait"] == trait)
                & (df["kb"] == kb)
                & (df["metric"] == metric)
                & (df["tissue"] == tissue)
            ]

            if len(result) != 1:

                raise ValueError(
                    f"Expected one result for "
                    f"{trait}, {kb}, {metric}, {tissue}"
                )

            result = result.iloc[0]

            observed = result["observed_mean"]
            bg_mean = result["background_mean"]
            empirical_p = result["empirical_p"]
            adjusted_p = result["adjusted_p"]

            # Plot null distribution
            sns.histplot(
                background_values,
                bins=35,
                color="#719ECE",
                edgecolor="white",
                alpha=0.8,
                ax=ax
            )

            # Background mean
            ax.axvline(
                bg_mean,
                color="black",
                linestyle="--",
                linewidth=2,
                label="Background mean"
            )

            # Observed candidate mean
            ax.axvline(
                observed,
                color="#C62828",
                linestyle="-",
                linewidth=2.5,
                label="Observed mean"
            )

            # Statistical annotation
            ax.text(
                0.97,
                0.95,
                f"Empirical p = {empirical_p:.3g}\n"
                f"Adjusted p = {adjusted_p:.3g}",
                transform=ax.transAxes,
                ha="right",
                va="top",
                fontsize=11,
                bbox={
                    "facecolor": "white",
                    "alpha": 0.85,
                    "edgecolor": "lightgray"
                }
            )

            # Subplot titles
            if metric == "tau":

                title = (
                    f"{trait.upper()} | {kb} kb"
                )

            else:

                title = (
                    f"{trait.upper()} | {tissue} | {kb} kb"
                )

            ax.set_title(
                title,
                fontsize=13,
                fontweight="bold"
            )

            ax.set_xlabel(
                f"Mean {label}",
                fontsize=11
            )

            ax.set_ylabel(
                "Number of random gene sets",
                fontsize=11
            )

            sns.despine(ax=ax)

    # Shared legend
    handles, legend_labels = (
        axes[0, 0].get_legend_handles_labels()
    )

    fig.legend(
        handles,
        legend_labels,
        loc="outside lower center",
        ncol=2,
        fontsize=12,
        frameon=False
    )

    fig.suptitle(
        f"Observed versus expression-matched background distributions\n"
        f"{label}",
        fontsize=20,
        fontweight="bold"
    )

    outfile = outdir / f"{metric}.background_distributions"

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


# Generate background distribution figures
for metric, label in metric_labels.items():

    plot_background_distributions(
        df,
        metric,
        label
    )


# In[ ]:





# In[ ]:





# In[ ]:


# investigating why t2d is only significant in the lung lol
trait = "t2d"
kb = 1000
metric = "z_score_transformed"

infile = f"{path}/{trait}.eur.kb_{kb}.{metric}_metric.tsv"

df = pd.read_csv(infile, sep="\t")

# Ensure each gene is represented once
df = df.drop_duplicates(subset="ensembl_id")

# Identify genes with highest lung specificity
top_lung_genes = df.sort_values(
    by="Lung",
    ascending=False
)

print(top_lung_genes[
    ["ensembl_id", "Lung", "Pancreas", "Liver",
     "Adipose_Subcutaneous", "Adipose_Visceral_Omentum"]
].head(20))[[

