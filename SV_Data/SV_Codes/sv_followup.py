# Aim 2 follow-up (run after sv_candidates.py). Needs: pandas, scipy
#   1. Is there SV-eQTL enrichment without the MHC and 17q21.31 loci?
#   2. Gene names for the candidate SV-eQTLs
#   3. SZ SV-eQTL x tissue table for the figure

import pandas as pd
from scipy.stats import fisher_exact, false_discovery_control

# ---- gene names and positions from the Ensembl GRCh37 annotation ----
gtf = pd.read_csv("Homo_sapiens.GRCh37.87.gtf.gz", sep="\t", comment="#", header=None,
                  dtype={0: str}, usecols=[0, 2, 3, 4, 8], names=["chrom", "feature", "start", "end", "info"])
gtf = gtf[gtf["feature"] == "gene"]
gtf["gene_id"] = gtf["info"].str.extract(r'gene_id "(ENSG\d+)')[0]
gtf["gene_name"] = gtf["info"].str.extract(r'gene_name "([^"]+)')[0]

# genes in the MHC (chr6:28.5-33.4 Mb) and 17q21.31 (chr17:43.4-45.0 Mb), GRCh37
complex_genes = set(gtf.query('(chrom == "6" and end > 28_477_797 and start < 33_448_354) or '
                              '(chrom == "17" and end > 43_400_000 and start < 45_000_000)')["gene_id"])


def genes(path):
    """All Ensembl gene IDs found anywhere in a file."""
    return set(pd.read_csv(path, sep="\t", header=None, dtype=str).stack().str.findall(r"ENSG\d+").explode().dropna())


# ---- 1. rerun the trait-tissue test without those genes ----
universe = genes("anika_data/gtex/tissue_metrics/all_genes.eur.tau_metric.tsv") - complex_genes
eqtls = pd.read_csv("scott_eqtls_all_hg38.tsv", sep="\t", low_memory=False)
eqtls = eqtls[eqtls["gene_id"].isin(universe)]

expected = {"cad": "Artery_Coronary|Artery_Aorta|Heart",
            "t2d": "Pancreas|Adipose|Liver|Muscle",
            "scz": "Brain"}
rows = []
for trait, pattern in expected.items():
    cand = genes(f"anika_data/gtex/{trait}.eur.kb_250.annotated.lead.gtex.tsv")
    for tissue, t in eqtls[eqtls["tissue"].str.contains(pattern)].groupby("tissue"):
        table = pd.crosstab(t["gene_id"].isin(cand), t["lead_variant_type"] == "SV")
        table = table.reindex(index=[True, False], columns=[True, False], fill_value=0)
        odds, p = fisher_exact(table, alternative="greater")
        rows.append({"trait": trait, "tissue": tissue, "cand_sv": table.iloc[0, 0],
                     "cand_egenes": table.iloc[0].sum(), "odds_ratio": odds, "p": p})
res = pd.DataFrame(rows)
res["fdr"] = false_discovery_control(res["p"])
res.sort_values("p").to_csv("sv_enrichment_without_mhc_17q21.tsv", sep="\t", index=False)
print(f"Without {len(complex_genes)} MHC / 17q21.31 genes:\n", res.sort_values("p").round(4).to_string(index=False))

# ---- 2. add gene names to the candidate hits ----
hits = pd.read_csv("sv_candidate_hits.tsv", sep="\t", low_memory=False)
hits = hits.merge(gtf[["gene_id", "gene_name"]], on="gene_id", how="left")
hits["gene_name"] = hits["gene_name"].fillna(hits["gene_id"])
hits["complex_locus"] = hits["gene_id"].isin(complex_genes)
hits.to_csv("sv_candidate_hits_named.tsv", sep="\t", index=False)

# ---- 3. SZ SV-eQTL x tissue grid (1 = active), for the figure ----
scz = hits.query('trait == "scz" and window == "kb_250"')
grid = pd.crosstab(scz["gene_name"] + " | " + scz["lead_sv"], scz["tissue"]).clip(upper=1)
grid = grid[sorted(grid.columns, key=lambda t: (not t.startswith("Brain"), t))]    # brain first
grid.insert(0, "n_tissues", grid.sum(axis=1))
grid.sort_values("n_tissues", ascending=False).to_csv("scz_sv_eqtl_tissue_grid.tsv", sep="\t")
print(grid["n_tissues"].sort_values(ascending=False).head(10))
