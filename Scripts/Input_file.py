
import argparse #Python library to reading command-line arguments


def parse_group(text): #converts group string to a tuple
    """'oxLDL:SRR1,SRR2,SRR3' -> ('oxLDL', ['SRR1', 'SRR2', 'SRR3'])"""
    if ":" not in text: #if the format is incorrect will give an error
        raise argparse.ArgumentTypeError(f"'{text}' should look like name:s1,s2,s3")
    name, members = text.split(":", 1) #splits only at the first colon incase the names also have a colon
    samples = [s.strip() for s in members.split(",") if s.strip()] #splits members on commas, strips whitespace from each piece
    if not name or not samples:
        raise argparse.ArgumentTypeError(f"'{text}' needs a name and at least one sample")
    return name, samples

def get_args(argv=None):
    p = argparse.ArgumentParser(
        description="Shared settings for the RNA-seq PCA / DESeq2 / volcano scripts",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    ) # Creates a parser

    #Arguments for Pydeseq:
    p.add_argument("counts_file", help="salmon.merged.gene_counts.tsv")
    p.add_argument("groups", nargs="+", type=parse_group, metavar="NAME:S1,S2,...")

    # -- means optional flags. If the user does not input anything, it will use the default values
    p.add_argument("--numerator", help="default: first group")
    p.add_argument("--denominator", help="default: second group")

    p.add_argument("--padj", type=float, default=0.05)
    p.add_argument("--lfc", type=float, default=1.0)
    p.add_argument("--min-samples", type=int, default=3)
    p.add_argument("--outdir", default=".")

    #Arguments for PCA:
    p.add_argument("--n-components", type=int, default=5, help="components in the final PCA")
    p.add_argument("--outlier-pcs", type=int, default=2, help="PCs used for outlier distances")
    p.add_argument("--outlier-factor", type=float, default=3.0,
                   help="nearest-neighbor distance multiplier for outliers")
    p.add_argument("--pca-min-expr", type=float, default=1.0, help="minimum TPM for a gene to count as expressed")
    p.add_argument("--pca-min-samples", type=int, default=2, help="samples that must reach --pca-min-expr")

    #Arguments for heatmap:
    p.add_argument("--top-genes", type=int, default=50)
    p.add_argument("--min-count", type=int, default=10)

    #Arguments for Volcano plot
    p.add_argument("--n-label", type=int, default=15, help="Number of top genes to label")

    #Arguments for GSEA
    p.add_argument("--prerank_min_size", type=int, default=15, help="Minimum size of prerank genes per sample")
    p.add_argument("--prerank_max_size", type=int, default=500, help="Minimum size of prerank genes per sample")

    args = p.parse_args(argv) #actually reads the command line, checks against everything above, and returns a args object

    # Post-processing and validation, done once for every script
    args.groups = dict(args.groups)                    # {'oxLDL': [...], 'Buffer': [...]}
    names = list(args.groups) #Gets all the names
    if len(names) < 2:
        p.error("need at least two groups") #gives error if there is only 1 sample.

    args.samples = [s for g in args.groups.values() for s in g] #all samples in one list
    args.sample_to_group = {s: g for g, ss in args.groups.items() for s in ss} #dictionary that maps each sample back to its group:
    args.numerator = args.numerator or names[0]
    args.denominator = args.denominator or names[1]
    for g in (args.numerator, args.denominator): #Checks that any numerator/denominator you supplied actually matches a group name
        if g not in args.groups:
            p.error(f"unknown group '{g}'. Available: {names}")
    return args #finished settings object



if __name__ == "__main__": #only runs when you run this file specifically. Not the other files that call upon this
    args = get_args() #Test config and returns the saved values.
    print("counts_file :", args.counts_file)
    print("groups      :", args.groups)
    print("samples     :", args.samples)
    print("sample->grp :", args.sample_to_group)
    print("contrast    :", args.numerator, "vs", args.denominator)
    print("padj / lfc  :", args.padj, "/", args.lfc)
    print("min count   :", args.min_count, "in", args.min_samples, "samples")
    print("top genes   :", args.top_genes)
    print("outdir      :", args.outdir)