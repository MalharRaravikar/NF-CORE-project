import gseapy as gp
from gseapy import Msigdb
from PyDeseq_fun import Pydeseq
from pathlib import Path
from Input_file import get_args

args = get_args()
outdir = Path(args.outdir)
outdir.mkdir(parents=True, exist_ok=True)

res = Pydeseq(args.counts_file, args.groups,
              args.numerator, args.denominator,
              min_count=args.min_count, min_samples=args.min_samples)


# --- Load MSigDB collections ---
# Ranked list: DESeq2 Wald stat, one value per gene symbol
rnk = (
    res.dropna(subset=["gene_name", "stat"])
         .drop_duplicates(subset="gene_name")
         .set_index("gene_name")["stat"]
         .sort_values(ascending=False)
)

hallmark = Msigdb().get_gmt(category="h.all", dbver="2026.2.Hs")

pre_res = gp.prerank(
    rnk=rnk,                      # the Series, not deseq
    gene_sets=hallmark,
    min_size=15,
    max_size=500,
    permutation_num=1000,
    outdir="gsea_results/hallmark",
    seed=42,
)

res = pre_res.res2d
res.to_csv("gsea_results/hallmark_results.csv")
print(res[["Term", "NES", "FDR q-val"]].head(10))

# One classic 3-panel enrichment plot per significant set
sig = res[res["FDR q-val"] < args.padj].Term.tolist()
for term in sig:
    gp.gseaplot(rank_metric=pre_res.ranking, term=term,
                ofname=f"gsea_results/gsea_{term}.png",
                **pre_res.results[term])

group_names = list(args.groups)
for term in sig:
    clean_term = term.replace("_", " ")
    gp.gseaplot(
        rank_metric=pre_res.ranking,
        term=clean_term,
        pheno_pos=group_names[0],               # positive stat side (up in oxLDL)
        pheno_neg=group_names[1],               # negative stat side (up in Buffer)
        ofname=f"gsea_results/gsea_{term}.png",
        **pre_res.results[term],
    )