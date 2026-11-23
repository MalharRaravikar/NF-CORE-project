def Pydeseq(File, groups):
    import pandas as pd
    import sys
    from pydeseq2.dds import DeseqDataSet
    from pydeseq2.ds import DeseqStats
    df = pd.read_csv(File, sep="\t", index_col=0)  # gene_id becomes the row index
    gene_names = df.pop("gene_name")  # keep names separately, leave only numeric columns
    samples = groups[sys.argv[2]] + groups[sys.argv[6]]
    counts = df[samples].round().astype(int).T  # samples x genes, integer counts
    counts = counts.loc[:, (counts >= 10).sum(axis=0) >= 3]  # drop genes with very low counts

    meta = pd.DataFrame(
        {"condition": [sys.argv[2]] * len(groups[sys.argv[2]]) + [sys.argv[6]] * len(groups[sys.argv[6]])},
        index=samples)

    dds = DeseqDataSet(counts=counts, metadata=meta, design="~condition")
    dds.deseq2()

    stat = DeseqStats(dds, contrast=["condition", sys.argv[2], sys.argv[6]], quiet = True)  # positive log2FC = higher in oxLDL
    stat.summary()
    deseq = stat.results_df.copy()
    deseq.insert(0, "gene_name", gene_names.reindex(deseq.index))
    deseq = deseq.sort_values("padj")

    deseq.to_csv("pydeseq2_all_genes.csv")
    return deseq