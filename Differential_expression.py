import sys #So can read
from PyDeseq_fun import Pydeseq #Import function from different file

File = sys.argv[1] #Use configuration to find CSV file
groups = {sys.argv[2]: [sys.argv[3], sys.argv[4], sys.argv[5]], #Use configuration to set samples to groups
          sys.argv[6]: [sys.argv[7], sys.argv[8], sys.argv[9]]}

res = Pydeseq(File, groups) #Run the function from the other file

res.to_csv("pydeseq2_all_genes.csv") #saves file to a CSV

print("Genes with padj < 0.05:", int((res.padj < 0.05).sum())) #Return how many had Padj less than 0.05
print("Genes with padj < 0.05 and |log2FC| > 1:",
        int(((res.padj < 0.05) & (res.log2FoldChange.abs() > 1)).sum())) #Return how many had low Padj and more than 1 fold difference
print(res.head(5)) #Show the top 5 lines
# The function saves the results in the CSV file so you can see everything.

