import gseapy as gp
import pandas as pd
import sys
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats
from gseapy import Msigdb
import matplotlib.pyplot as plt


COUNTS = sys.argv[1]
groups = {sys.argv[2]: [sys.argv[3], sys.argv[4], sys.argv[5]],
          sys.argv[6]: [sys.argv[7], sys.argv[8], sys.argv[9]]}

df = pd.read_csv(COUNTS, sep="\t", index_col=0)   # gene_id becomes the row index
gene_names = df.pop("gene_name")                  # keep names separately, leave only numeric columns

samples = groups[sys.argv[2]] + groups[sys.argv[6]]
counts = df[samples].round().astype(int).T            # samples x genes, integer counts
counts = counts.loc[:, (counts >= 10).sum(axis=0) >= 3]   # drop genes with very low counts

meta = pd.DataFrame({"condition": [sys.argv[2]] * len(groups[sys.argv[2]]) + [sys.argv[6]] * len(groups[sys.argv[6]])},
                    index=samples)

try:
    dds = DeseqDataSet(counts=counts, metadata=meta, design="~condition")
except TypeError:                                     # older PyDESeq2 versions
    dds = DeseqDataSet(counts=counts, metadata=meta, design_factors="condition")
dds.deseq2()

stat = DeseqStats(dds, contrast=["condition", sys.argv[2], sys.argv[6]])   # positive log2FC = higher in oxLDL
stat.summary()
deseq = stat.results_df.copy()
deseq.insert(0, "gene_name", gene_names.reindex(deseq.index))
deseq = deseq.sort_values("padj")


# --- Load MSigDB collections ---
# Ranked list: DESeq2 Wald stat, one value per gene symbol
rnk = (
    deseq.dropna(subset=["gene_name", "stat"])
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
sig = res[res["FDR q-val"] < 0.05].Term.tolist()
for term in sig:
    gp.gseaplot(rank_metric=pre_res.ranking, term=term,
                ofname=f"gsea_results/gsea_{term}.png",
                **pre_res.results[term])

for term in sig:
    clean_term = term.replace("_", " ")
    gp.gseaplot(
        rank_metric=pre_res.ranking,
        term=clean_term,
        pheno_pos=sys.argv[2],               # positive stat side (up in oxLDL)
        pheno_neg=sys.argv[6],               # negative stat side (up in Buffer)
        ofname=f"gsea_results/gsea_{term}.png",
        **pre_res.results[term],
    )