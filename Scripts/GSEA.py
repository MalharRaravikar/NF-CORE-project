#Imports all the necessary packages
import gseapy as gp
from gseapy import Msigdb
from PyDeseq_fun import Pydeseq
from pathlib import Path
from Input_file import get_args

#Gets the user input through the Input_file
args = get_args()
outdir = Path(args.outdir)
outdir.mkdir(parents=True, exist_ok=True)

#Runs the parameters through the Pydeseq.py file and gets a csv of normalized gene data
res = Pydeseq(args.counts_file, args.groups,
              args.numerator, args.denominator,
              min_count=args.min_count, min_samples=args.min_samples)


# --- Load A collections ---
# Ranked list: DESeq2 Wald stat, one value per gene symbol
rnk = (
    res.dropna(subset=["gene_name", "stat"]) #Drops genes without a value
         .drop_duplicates(subset="gene_name") #drops duplicate genes
         .set_index("gene_name")["stat"]
         .sort_values(ascending=False)
)

#Uses the hallmark database from msigdb
hallmark = Msigdb().get_gmt(category="h.all", dbver="2026.2.Hs")

#Runs a preranked GSEA using the Python Package
pre_res = gp.prerank(
    rnk=rnk,   #Ranked gene list
    gene_sets=hallmark, #Database to look at
    min_size=args.prerank_min_size, #Sets with less than 15 genes are removed cause they are too noisy
    max_size=args.prerank_max_size, #Sets with more than 500 genes are removed cause they are too broad
    permutation_num=1000, #GSEA shuffles the gene labels 1000 times and sees how often a random set scores as high as the real one
    outdir="gsea_results/hallmark", #gseapy writes its own output files
    seed=42, #makes the permutations reproducible
)

res = pre_res.res2d #main results table with one row per gene set
res.to_csv("gsea_results/hallmark_results.csv") #saves data
print(res[["Term", "NES", "FDR q-val"]].head(10)) #allows us to see the first 10 rows

# One classic 3-panel enrichment plot per significant set
sig = res[res["FDR q-val"] < args.padj].Term.tolist() #keeps only the genes with a significant padj value
for term in sig: #running enrichment score curve
    gp.gseaplot(rank_metric=pre_res.ranking, term=term,
                ofname=f"gsea_results/gsea_{term}.png",
                **pre_res.results[term])

group_names = list(args.groups)
for term in sig:
    clean_term = term.replace("_", " ") #Gets rid of the _ in the title
    gp.gseaplot( #replots everything with cleaner data
        rank_metric=pre_res.ranking,
        term=clean_term,
        pheno_pos=group_names[0],               # positive stat side (up in oxLDL)
        pheno_neg=group_names[1],               # negative stat side (up in Buffer)
        ofname=f"gsea_results/gsea_{term}.png",
        **pre_res.results[term],
    )