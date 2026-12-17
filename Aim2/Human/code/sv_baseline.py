# Aim 2, part 1: genome-wide SV-eQTL baseline (no GWAS genes needed yet).
# Data: Scott et al. 2021 (Genome Res) Supplemental Table S2 + Ensembl GRCh37 release 87 annotation.
# Needs: pandas, openpyxl
#
# Each SV-eQTL is checked two ways:
#   sv_in_exon  - SV overlaps any exon of its eGene (includes UTRs)
#   sv_in_cds   - SV overlaps the coding sequence of its eGene (matches Scott et al.'s "coding")
#
# Outputs:
#   sv_eqtls_all.tsv          every SV-eQTL, with SV type, sv_in_exon, sv_in_cds (reuse later for candidates)
#   sv_eqtl_by_tissue.tsv     per tissue: eGenes, SV-eQTLs, fraction
#   sv_eqtl_by_type.tsv       per SV type: count, and fraction in exons / in coding sequence

import pandas as pd

SV_TABLE = "supp_gr.275488.121_Supplemental_Table_S2.xlsx"
GTF = "Homo_sapiens.GRCh37.87.gtf.gz"

# ---- 1. load the eQTL table ----
sv = pd.read_excel(SV_TABLE, sheet_name="eQTLs", skiprows=2)
sv["gene_id"] = sv["gene"].str.split(".").str[0]
sv["is_sv_eqtl"] = sv["lead_variant_type"] == "SV"

# ---- 2. per-tissue summary ----
by_tissue = sv.groupby("tissue").agg(egenes=("gene_id", "nunique"),
                                     sv_eqtls=("is_sv_eqtl", "sum"))
by_tissue["sv_fraction"] = by_tissue["sv_eqtls"] / by_tissue["egenes"]
by_tissue.sort_values("sv_fraction", ascending=False).to_csv("sv_eqtl_by_tissue.tsv", sep="\t")

# ---- 3. SV-eQTLs only: type and coordinates ----
hits = sv[sv["is_sv_eqtl"]].copy()
hits["sv_type"] = hits["lead_sv"].str.split("_").str[1]   # e.g. LUMPY_DEL_123 -> DEL
hits[["chrom", "sv_start", "sv_end"]] = hits["lead_sv_coord"].str.extract(r"(\w+):(\d+)-(\d+)")
hits[["sv_start", "sv_end"]] = hits[["sv_start", "sv_end"]].astype(int)

# ---- 4. load gene annotation ----
gtf = pd.read_csv(GTF, sep="\t", comment="#", header=None, dtype={"chrom": str},
                  usecols=[0, 2, 3, 4, 8], names=["chrom", "feature", "start", "end", "info"])
gtf["chrom"] = gtf["chrom"].str.replace("chr", "")   # in case of chr1-style names
gtf["gene_id"] = gtf["info"].str.extract(r'gene_id "(ENSG\d+)')[0]

# ---- 5. does each SV overlap its own eGene's exons / coding sequence? ----
for feature, col in [("exon", "sv_in_exon"), ("CDS", "sv_in_cds")]:
    regions = gtf.loc[gtf["feature"] == feature, ["chrom", "start", "end", "gene_id"]]
    pairs = hits.merge(regions, on=["chrom", "gene_id"])
    pairs["overlap"] = (pairs["sv_start"] <= pairs["end"]) & (pairs["sv_end"] >= pairs["start"])
    hit_ids = pairs.loc[pairs["overlap"], "eQTL_id"]
    hits[col] = hits["eQTL_id"].isin(hit_ids)

hits.to_csv("sv_eqtls_all.tsv", sep="\t", index=False)

# ---- 6. per-type summary ----
by_type = hits.groupby("sv_type").agg(sv_eqtls=("eQTL_id", "count"),
                                      in_exon=("sv_in_exon", "sum"),
                                      in_cds=("sv_in_cds", "sum"))
by_type["exon_fraction"] = by_type["in_exon"] / by_type["sv_eqtls"]
by_type["cds_fraction"] = by_type["in_cds"] / by_type["sv_eqtls"]
by_type.sort_values("sv_eqtls", ascending=False).to_csv("sv_eqtl_by_type.tsv", sep="\t")

print(by_tissue.sort_values("sv_fraction", ascending=False).to_string())
print(by_type.to_string())

# Scott et al. count unique SV-gene pairs (an SV-eQTL seen in 10 tissues counts once)
unique = hits.drop_duplicates(["lead_sv", "gene_id"])
for col, label in [("sv_in_exon", "exons"), ("sv_in_cds", "coding sequence")]:
    print(f"All rows: {hits[col].mean():.1%} in {label} | "
          f"unique SV-gene pairs ({len(unique):,}): {unique[col].mean():.1%} in {label}, "
          f"{1 - unique[col].mean():.1%} outside")
