import sys
from PyDeseq_fun import Pydeseq

File = sys.argv[1]
groups = {sys.argv[2]: [sys.argv[3], sys.argv[4], sys.argv[5]],
          sys.argv[6]: [sys.argv[7], sys.argv[8], sys.argv[9]]}

res = Pydeseq(File, groups)

print("Genes with padj < 0.05:", int((res.padj < 0.05).sum()))
print("Genes with padj < 0.05 and |log2FC| > 1:",
        int(((res.padj < 0.05) & (res.log2FoldChange.abs() > 1)).sum()))
print(res.head(5))

