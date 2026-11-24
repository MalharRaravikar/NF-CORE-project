import sys #So can read
from PyDeseq_fun import Pydeseq #Import function from different file

File = sys.argv[1] #Use configuration to find CSV file

groups = {}
# makes a dictionary with
for arg in sys.argv[2:]:
    name, samples = arg.split(":")
    groups[name] = samples.split(",")

res = Pydeseq(File, groups) #Run the function from the other file

try:
    res.to_csv("pydeseq2_all_genes.csv") #saves file to a CSV
    print("Genes with padj < 0.05:", int((res.padj < 0.05).sum()))  # Return how many had Padj less than 0.05
    print("Genes with padj < 0.05 and |log2FC| > 1:",
          int(((res.padj < 0.05) & (
                      res.log2FoldChange.abs() > 1)).sum()))  # Return how many had low Padj and more than 1 fold difference
    print(res.head(5))  # Show the top 5 lines
except AttributeError:
    print(res)



