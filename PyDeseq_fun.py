#Since I was using the Pydeseq functionality in multiple Python files, instead of writing it again, I made this function which can be called upon


def Pydeseq(File, groups): #Function takes in file and group dictionaries
    import pandas as pd #series of imports needed.
    import sys
    from pydeseq2.dds import DeseqDataSet
    from pydeseq2.ds import DeseqStats

    df = pd.read_csv(File, sep="\t", index_col=0)  # gene_id becomes the row index
    gene_names = df.pop("gene_name")  # keep names separately, leave only numeric columns
    samples = groups[sys.argv[2]] + groups[sys.argv[6]] # For the configuration file format, this is the
    counts = df[samples].round().astype(int).T  # samples x genes, integer counts
    counts = counts.loc[:, (counts >= 10).sum(axis=0) >= 3]  # drop genes with very low counts

    meta = pd.DataFrame(
        {"condition": [sys.argv[2]] * len(groups[sys.argv[2]]) + [sys.argv[6]] * len(groups[sys.argv[6]])},
        index=samples) # Builds the data table

    dds = DeseqDataSet(counts=counts, metadata=meta, design="~condition") #adds the count matrix to data table
    dds.deseq2() #Fits the model (normalizes the size factor, estimates dispersion, and negative binomial)

    stat = DeseqStats(dds, contrast=["condition", sys.argv[2], sys.argv[6]], quiet = True)  # positive log2FC = higher in oxLDL. The quiet = True just prevent the code from printing a table
    stat.summary() #runs the Wald test
    deseq = stat.results_df.copy() #Makes a copy so that the original file isnt altered
    deseq.insert(0, "gene_name", gene_names.reindex(deseq.index))
    deseq = deseq.sort_values("padj") #sorts by lowest padj values

    return deseq #returns a table