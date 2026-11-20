import sys
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats

COUNTS = sys.argv[1]
groups = {sys.argv[2]: [sys.argv[3], sys.argv[4], sys.argv[5]],
          sys.argv[6]: [sys.argv[7], sys.argv[8], sys.argv[9]]}

df = pd.read_csv(COUNTS, sep="\t", index_col=0)   # gene_id becomes the row index
gene_names = df.pop("gene_name")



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

#print("Genes with padj < 0.05:", int((deseq.padj < 0.05).sum()))
#print("Genes with padj < 0.05 and |log2FC| > 1:",int(((deseq.padj < 0.05) & (deseq.log2FoldChange.abs() > 1)).sum()))
#print(deseq.head(5))

padj_cutoff = 0.05      # significance cutoff
lfc_cutoff = 1          # fold-change cutoff (log2)
n_labels = 15           # how many top genes to label

# Keep genes that have a p-value, and compute the y-axis value
plot_df = deseq.dropna(subset=["log2FoldChange", "padj"]).copy()
plot_df["neg_log10_padj"] = -np.log10(plot_df["padj"])

# Decide which genes are significant, and in which direction
significant = (plot_df["padj"] < padj_cutoff) & (plot_df["log2FoldChange"].abs() >= lfc_cutoff)
up = significant & (plot_df["log2FoldChange"] > 0)
down = significant & (plot_df["log2FoldChange"] < 0)
not_sig = ~significant

# Draw the three groups in different colors
fig, ax = plt.subplots(figsize=(10, 7))
ax.scatter(plot_df.loc[not_sig, "log2FoldChange"], plot_df.loc[not_sig, "neg_log10_padj"],
           color="#B8B8B8", s=18, alpha=0.55, label=f"Not significant (n={not_sig.sum()})")
ax.scatter(plot_df.loc[down, "log2FoldChange"], plot_df.loc[down, "neg_log10_padj"],
           color="#2878B5", s=25, alpha=0.85, label=f"Downregulated (n={down.sum()})")
ax.scatter(plot_df.loc[up, "log2FoldChange"], plot_df.loc[up, "neg_log10_padj"],
           color="#D62728", s=25, alpha=0.85, label=f"Upregulated (n={up.sum()})")

# Dashed cutoff lines
ax.axhline(-np.log10(padj_cutoff), color="black", linestyle="--", linewidth=1)
ax.axvline(lfc_cutoff, color="black", linestyle="--", linewidth=1)
ax.axvline(-lfc_cutoff, color="black", linestyle="--", linewidth=1)

# Label the most significant genes
top_genes = plot_df[significant].nsmallest(n_labels, "padj")
for _, row in top_genes.iterrows():
    ax.annotate(str(row["gene_name"]), (row["log2FoldChange"], row["neg_log10_padj"]),
                xytext=(4, 4), textcoords="offset points", fontsize=7)

ax.set_xlabel("log2 fold change")
ax.set_ylabel("-log10 adjusted p-value")
ax.set_title(f"Volcano plot: {sys.argv[2]} vs {sys.argv[6]}")
ax.legend(frameon=False, fontsize=8)
fig.tight_layout()
fig.savefig("volcano_plot.png", dpi=300)
plt.show()
#print("Saved volcano_plot.png")