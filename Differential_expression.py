from Input_file import get_args
from PyDeseq_fun import Pydeseq #Import function from different file
from pathlib import Path


args = get_args() #Gets the inputs from the config file

res = Pydeseq(args.counts_file, args.groups,
              args.numerator, args.denominator,
              min_count=args.min_count, min_samples=args.min_samples) #runs the data through the Pydeseq function made in another file

outdir = Path(args.outdir) #saves the result
outdir.mkdir(parents=True, exist_ok=True) #changes name to a path object
res.to_csv(outdir / f"pydeseq2_{args.numerator}_vs_{args.denominator}.csv") #saves file

sig_p = res.padj < args.padj #compares the genes to the cutoffs. Gives a T/F column for each gene
sig_both = sig_p & (res.log2FoldChange.abs() > args.lfc) #looks at genes that pass the sig_p and the long2fold change


print(f"Genes with padj < {args.padj}:", int(sig_p.sum())) #prints number of genes in sig_p
print(f"Genes with padj < {args.padj} and |log2FC| > {args.lfc}:", int(sig_both.sum())) #prints the number of genes passed by p-value and long2fold change threshold specified.
print(res.head(args.top_genes)) #prints to top genes (number mentioned in the config)


