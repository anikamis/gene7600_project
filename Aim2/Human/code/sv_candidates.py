# Aim 2: are GWAS candidate genes more likely than other genes to have an SV-eQTL?
# Needs: pandas, scipy (both in the gene7600 conda env)

import glob
import pandas as pd
from scipy.stats import fisher_exact, false_discovery_control

# ---- inputs ----
eqtls = pd.read_csv("scott_eqtls_all_hg38.tsv", sep="\t", low_memory=False)  # all eQTLs (lift_to_hg38.py)
sv = pd.read_csv("sv_eqtls_all.tsv", sep="\t", low_memory=False)             # SV-eQTLs (sv_baseline.py)
eqtls["is_sv"] = eqtls["lead_variant_type"] == "SV"
sv["location"] = "outside exons"
sv.loc[sv["sv_in_exon"], "location"] = "UTR"
sv.loc[sv["sv_in_cds"], "location"] = "coding"


def genes(path):
    """All Ensembl gene IDs in a file, from whichever column holds them (version numbers dropped)."""
    text = pd.read_csv(path, sep="\t", header=None, dtype=str).stack()
    return set(text.str.findall(r"ENSG\d+").explode().dropna())


all_genes = genes("anika_data/gtex/tissue_metrics/all_genes.eur.tau_metric.tsv")

# ---- 1. candidates vs background in every tissue ----
# compared: genes in Anika's gene list that have an eQTL in that tissue (candidates were chosen using eQTLs)
eqtls = eqtls[eqtls["gene_id"].isin(all_genes)]
rows, hits = [], []
for path in sorted(glob.glob("anika_data/gtex/*.annotated.lead.gtex.tsv")):
    trait, _, window = path.split("/")[-1].split(".")[:3]      # e.g. cad, eur, kb_250
    cand = genes(path) & all_genes
    for tissue, t in eqtls.groupby("tissue"):
        is_cand = t["gene_id"].isin(cand)
        table = pd.crosstab(is_cand, t["is_sv"]).reindex(index=[True, False], columns=[True, False], fill_value=0)
        odds, p = fisher_exact(table, alternative="greater")
        rows.append({"trait": trait, "window": window, "tissue": tissue,
                     "cand_egenes": is_cand.sum(), "cand_sv": table.loc[True, True],
                     "bg_egenes": (~is_cand).sum(), "bg_sv": table.loc[False, True],
                     "odds_ratio": odds, "p": p})
    hits.append(sv[sv["gene_id"].isin(cand)].assign(trait=trait, window=window))

res = pd.DataFrame(rows)
res = res[res["cand_egenes"] > 0]
res["fdr"] = res.groupby("window")["p"].transform(false_discovery_control)
res.sort_values("p").to_csv("sv_enrichment.tsv", sep="\t", index=False)

# ---- 2. candidate genes with an SV-eQTL ----
hits = pd.concat(hits, ignore_index=True)
hits.to_csv("sv_candidate_hits.tsv", sep="\t", index=False)

# ---- 3. where candidate SV-eQTLs fall vs genome-wide (unique SV-gene pairs, %) ----
loc = pd.concat([sv.assign(trait="genome-wide", window=""), hits], ignore_index=True).drop_duplicates(
    ["trait", "window", "lead_sv", "gene_id"])
loc = pd.crosstab([loc["trait"], loc["window"]], loc["location"], normalize="index").mul(100).round(1)
loc.to_csv("sv_candidate_location.tsv", sep="\t")

print(res[res["window"] == "kb_250"].sort_values("p").head(15).round(4).to_string(index=False))
print(loc)

# ---- 4. pre-specified trait tissues only (main test: fewer tests, so more power) ----
expected = {"cad": ["Artery_Coronary", "Artery_Aorta", "Heart_Left_Ventricle", "Heart_Atrial_Appendage"],
            "t2d": ["Pancreas", "Adipose_Subcutaneous", "Adipose_Visceral_Omentum", "Liver", "Muscle_Skeletal"],
            "scz": [t for t in res["tissue"].unique() if t.startswith("Brain")]}
pre = res[[t in expected.get(tr, []) for tr, t in zip(res["trait"], res["tissue"])]].copy()
pre["fdr"] = pre.groupby("window")["p"].transform(false_discovery_control)
pre.sort_values("p").to_csv("sv_enrichment_trait_tissues.tsv", sep="\t", index=False)
print("\nPre-specified trait tissues, 250 kb:")
print(pre[pre["window"] == "kb_250"].sort_values("p").round(4).to_string(index=False))

# number of unique SV-gene pairs behind each row of the location table
print("\nUnique SV-gene pairs per trait:")
print(hits.drop_duplicates(["trait", "window", "lead_sv", "gene_id"]).groupby(["trait", "window"]).size())
