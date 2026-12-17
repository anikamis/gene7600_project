# Are our candidate SV-eQTL regions conserved in other primates?
# Lifts 20 evenly spaced points across each SV (hg19) to 5 primate genomes.
# Needs: pandas, numpy, pyliftover (in the gene7600 env) + the 5 UCSC chain files
#   frac_mapped: share of points that lift over (1 = whole region present, 0 = missing)
#   span_ratio:  region length in that species / length in human (far from 1 = rearranged)

import numpy as np
import pandas as pd
from pyliftover import LiftOver

SPECIES = {"chimp": "PanTro6", "bonobo": "PanPan3", "gorilla": "GorGor5",
           "orangutan": "PonAbe3", "macaque": "RheMac10"}     # closest to farthest

# one row per unique candidate SV (250 kb clumping)
hits = pd.read_csv("sv_candidate_hits_named.tsv", sep="\t", low_memory=False).query('window == "kb_250"')
svs = hits.groupby(["lead_sv", "lead_sv_coord", "sv_type"]).agg(
    genes=("gene_name", lambda x: ",".join(set(x))),
    traits=("trait", lambda x: ",".join(set(x))),
    n_tissues=("tissue", "nunique")).reset_index()
coords = svs["lead_sv_coord"].str.extract(r"(\w+):(\d+)-(\d+)")


def conservation(lo, chrom, start, end):
    points = np.linspace(int(start), int(end) - 1, 20).astype(int)
    lifted = [hit[0] for p in points if (hit := lo.convert_coordinate("chr" + chrom, int(p)))]
    frac = len(lifted) / len(points)
    one_chrom = len({h[0] for h in lifted}) == 1
    pos = [h[1] for h in lifted]
    ratio = (max(pos) - min(pos)) / max(points[-1] - points[0], 1) if len(pos) > 1 and one_chrom else np.nan
    return frac, ratio


for species, build in SPECIES.items():
    lo = LiftOver(f"hg19To{build}.over.chain.gz")
    svs[[f"{species}_frac_mapped", f"{species}_span_ratio"]] = [
        conservation(lo, *c) for c in coords.itertuples(index=False)]

svs = svs.sort_values("n_tissues", ascending=False).round(2)
svs.to_csv("sv_primate_conservation.tsv", sep="\t", index=False)
print(svs.filter(regex="lead_sv$|genes|n_tissues|frac_mapped").to_string(index=False))
