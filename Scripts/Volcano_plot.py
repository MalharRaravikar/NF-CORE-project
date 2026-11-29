#Import all the necessary packages
import numpy as np
import matplotlib.pyplot as plt
from PyDeseq_fun import Pydeseq
from pathlib import Path
from Input_file import get_args

#Get input from config file
args = get_args()
outdir = Path(args.outdir)
outdir.mkdir(parents=True, exist_ok=True)

# Puts a series of parameters into the DEseq2 file
res = Pydeseq(args.counts_file, args.groups,
              args.numerator, args.denominator,
              min_count=args.min_count, min_samples=args.min_samples)


# the parameters for making the graph. Gets the values from default in the config file unless user changed it
padj_cutoff = args.padj      # significance cutoff
lfc_cutoff = args.lfc          # fold-change cutoff (log2)
n_labels = args.n_label           # how many top genes to label

# Keep genes that have a p-value, and compute the y-axis value
plot_df = res.dropna(subset=["log2FoldChange", "padj"]).copy()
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
top_genes = plot_df[significant].nsmallest(n_labels, "padj") #user can change the number of genes to label in the command line
for _, row in top_genes.iterrows():
    ax.annotate(str(row["gene_name"]), (row["log2FoldChange"], row["neg_log10_padj"]),
                xytext=(4, 4), textcoords="offset points", fontsize=7)

#gives the axis labels
ax.set_xlabel("log2 fold change")
ax.set_ylabel("-log10 adjusted p-value")
group_names = list(args.groups)
ax.set_title(f"Volcano plot: {group_names[0]} vs {group_names[1]}")
ax.legend(frameon=False, fontsize=8)
fig.tight_layout()
fig.savefig("volcano_plot.png", dpi=300)
plt.show()
