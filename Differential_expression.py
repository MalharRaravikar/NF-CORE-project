import pandas as pd
import numpy as np

COUNTS = "/Users/malhar/PycharmProjects/PythonProject/Final Project folder/NF-CORE project/RNAseq_outputs/salmon.merged.gene_counts.tsv"
groups = {"oxLDL": ["SRR32051509", "SRR32051510", "SRR32051511"],
          "Buffer": ["SRR32051512", "SRR32051513", "SRR32051514"]}

df = pd.read_csv(COUNTS, sep="\t", index_col=0)   # gene_id becomes the row index
gene_names = df.pop("gene_name")                  # keep names separately, leave only numeric columns

# normalize for sequencing depth (counts per million) so samples are comparable
cpm = df / df.sum() * 1e6

df1 = cpm[groups["oxLDL"]]     # oxLDL samples only
df2 = cpm[groups["Buffer"]]    # Buffer samples only

df1_mean = df1.mean(axis=1)    # one mean per gene
df2_mean = df2.mean(axis=1)

fold_change = (df1_mean + 1) / (df2_mean + 1)     # +1 avoids dividing by zero
result = pd.DataFrame({
    "gene_name": gene_names,
    "mean_oxLDL": df1_mean,
    "mean_Buffer": df2_mean,
    "fold_change": fold_change,
    "log2FC": np.log2(fold_change),
})

result = result[(df1_mean + df2_mean) >= 1]       # drop genes with almost no expression
result = result.sort_values("log2FC", key=abs, ascending=False)

print("Differential expression for all genes:\n", result.head(20))
result.to_csv("fold_change_all_genes.csv")


# ---------- PyDESeq2 (pip install pydeseq2) ----------
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats

samples = groups["oxLDL"] + groups["Buffer"]
counts = df[samples].round().astype(int).T            # samples x genes, integer counts
counts = counts.loc[:, (counts >= 10).sum(axis=0) >= 3]   # drop genes with very low counts

meta = pd.DataFrame({"condition": ["oxLDL"] * len(groups["oxLDL"]) + ["Buffer"] * len(groups["Buffer"])},
                    index=samples)

try:
    dds = DeseqDataSet(counts=counts, metadata=meta, design="~condition")
except TypeError:                                     # older PyDESeq2 versions
    dds = DeseqDataSet(counts=counts, metadata=meta, design_factors="condition")
dds.deseq2()

stat = DeseqStats(dds, contrast=["condition", "oxLDL", "Buffer"])   # positive log2FC = higher in oxLDL
stat.summary()
deseq = stat.results_df.copy()
deseq.insert(0, "gene_name", gene_names.reindex(deseq.index))
deseq = deseq.sort_values("padj")

print("Genes with padj < 0.05:", int((deseq.padj < 0.05).sum()))
print("Genes with padj < 0.05 and |log2FC| > 1:",
      int(((deseq.padj < 0.05) & (deseq.log2FoldChange.abs() > 1)).sum()))
print(deseq.head(5))
deseq.to_csv("pydeseq2_all_genes.csv")

# optional: put your simple fold changes next to the DESeq2 results
combined = deseq.join(result[["mean_oxLDL", "mean_Buffer", "log2FC"]].rename(columns={"log2FC": "simple_log2FC"}))
combined.to_csv("pydeseq2_with_simple_fold_change.csv")