# Lift Scott et al. 2021 coordinates from hg19 (GRCh37) to hg38, so they can be merged
# by position with Anika's GWAS / GTEx v11 data.
# Needs: pandas, pyliftover   (conda install -c bioconda pyliftover   or   pip install pyliftover)
#
# Adds hg38 columns to both tables:
#   sv_eqtls_all.tsv         -> sv_eqtls_all_hg38.tsv        (SV-eQTLs from sv_baseline.py)
#   Table S2 (all eQTLs)     -> scott_eqtls_all_hg38.tsv
# Columns added: lead_variant_chrom_hg38, lead_variant_pos_hg38, sv_chrom_hg38, sv_start_hg38, sv_end_hg38
# Positions that don't lift cleanly are left blank (NA).
# lead_variant_pos_hg38 is 1-based (like GWAS files); sv_start/sv_end_hg38 stay BED-style
# (0-based start, 1-based end), the same convention as Scott et al.'s coordinate columns.

import pandas as pd
from pyliftover import LiftOver

lo = LiftOver("hg19", "hg38")   # downloads the UCSC chain file the first time
# if that download fails, get hg19ToHg38.over.chain.gz yourself and use:
# lo = LiftOver("hg19ToHg38.over.chain.gz")


def lift(chrom, pos):
    """Lift one 0-based position. Returns (chrom, pos) in hg38, or (None, None)."""
    if pd.isna(chrom) or pd.isna(pos):
        return None, None
    hits = lo.convert_coordinate("chr" + str(chrom), int(pos))
    if not hits:
        return None, None
    return hits[0][0].replace("chr", ""), hits[0][1]


def add_hg38(df):
    # lead variant (SNV/indel/SV), coordinates like X:99904871-99904872
    v = df["lead_variant_coord"].str.extract(r"(\w+):(\d+)-(\d+)")
    lifted = [lift(c, s) for c, s in zip(v[0], v[1])]
    df["lead_variant_chrom_hg38"] = [c for c, p in lifted]
    df["lead_variant_pos_hg38"] = [p + 1 if p is not None else None for c, p in lifted]  # 1-based, like GWAS files

    # lead SV: lift start and end separately; keep only if both land on the same chromosome in order
    s = df["lead_sv_coord"].str.extract(r"(\w+):(\d+)-(\d+)")
    starts = [lift(c, p) for c, p in zip(s[0], s[1])]
    ends = [lift(c, float(p) - 1) for c, p in zip(s[0], s[2])]
    ok = [a[0] is not None and a[0] == b[0] and a[1] <= b[1] for a, b in zip(starts, ends)]
    df["sv_chrom_hg38"] = [a[0] if k else None for a, k in zip(starts, ok)]
    df["sv_start_hg38"] = [a[1] if k else None for a, k in zip(starts, ok)]
    df["sv_end_hg38"] = [b[1] + 1 if k else None for b, k in zip(ends, ok)]
    return df


# SV-eQTLs (output of sv_baseline.py)
hits = add_hg38(pd.read_csv("sv_eqtls_all.tsv", sep="\t"))
hits.to_csv("sv_eqtls_all_hg38.tsv", sep="\t", index=False)
print(f"SV-eQTLs: {hits['sv_start_hg38'].notna().mean():.1%} of SVs lifted to hg38")

# all eQTLs from Table S2
s2 = pd.read_excel("supp_gr.275488.121_Supplemental_Table_S2.xlsx", sheet_name="eQTLs", skiprows=2)
s2["gene_id"] = s2["gene"].str.split(".").str[0]
s2 = add_hg38(s2)
s2.to_csv("scott_eqtls_all_hg38.tsv", sep="\t", index=False)
print(f"All eQTLs: {s2['lead_variant_pos_hg38'].notna().mean():.1%} of lead variants, "
      f"{s2['sv_start_hg38'].notna().mean():.1%} of lead SVs lifted to hg38")
