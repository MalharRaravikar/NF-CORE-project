#Since I was using the Pydeseq functionality in multiple Python files, instead of writing it again, I made this function which can be called upon


def Pydeseq(File, groups, numerator=None, denominator=None, min_count=10, min_samples=3): #Function takes in file and group dictionaries
    import pandas as pd #series of imports needed.
    from pydeseq2.dds import DeseqDataSet
    from pydeseq2.ds import DeseqStats

    df = pd.read_csv(File, sep="\t", index_col=0)  # gene_id becomes the row index
    gene_names = df.pop("gene_name")  # keep names separately, leave only numeric columns

    samples = [s for group in groups.values() for s in group]
    conditions = [name for name, group in groups.items() for _ in group]

    #samples = groups[sys.argv[2]] + groups[sys.argv[6]] # For the configuration file format, this is the
    try:
        counts = df[samples].round().astype(int).T  # samples x genes, integer counts
    except KeyError:
        return "Sample not found"
    counts = counts.loc[:, (counts >= min_count).sum(axis=0) >= min_samples]  # drop genes with very low counts

    meta = pd.DataFrame({"condition": conditions}, index=samples)

    dds = DeseqDataSet(counts=counts, metadata=meta, design="~condition") #adds the count matrix to data table
    dds.deseq2() #Fits the model (normalizes the size factor, estimates dispersion, and negative binomial)

    # default contrast: first group vs second group
    group_names = list(groups)
    numerator =  numerator or group_names[0]  # positive log2FC = higher in this group
    denominator = denominator or group_names[1]

    stat = DeseqStats(dds, contrast=["condition", numerator, denominator], quiet=True)  # positive log2FC = higher in oxLDL. The quiet = True just prevent the code from printing a table
    stat.summary() #runs the Wald test
    deseq = stat.results_df.copy() #Makes a copy so that the original file isnt altered
    deseq.insert(0, "gene_name", gene_names.reindex(deseq.index))
    deseq = deseq.sort_values("padj") #sorts by lowest padj values

    return deseq #returns a table