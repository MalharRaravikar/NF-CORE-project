
# Import the necessary programs
import sys
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
from pathlib import Path
from Input_file import get_args

# ---------------------------------------------------------------
# STEP 1: Read configuration file and make data ready
# ---------------------------------------------------------------
#Look at configuration and determine what the file is
args = get_args()
outdir = Path(args.outdir)
outdir.mkdir(parents=True, exist_ok=True)


# in_file = sys.argv[1]
#
# # Empty dictionary that we will add the groups to
# groups = {}
#
# # makes a dictionary with
# for arg in sys.argv[2:]:
#     name, samples = arg.split(":")
#     groups[name] = samples.split(",")


top_n = args.top_genes #if no configuration is input, will default to 50
min_count = 10 #Gene needs to have 10 counts to be considered

sample_ids = [s for members in groups.values() for s in members] #Makes the list of sample names


# ---------------------------------------------------------------
# STEP 2: Load the counts table (genes = rows, samples = columns)
# ---------------------------------------------------------------
counts = pd.read_csv(in_file, sep=None, engine='python') #Load the table from the configuration file

missing = [s for s in sample_ids if s not in counts.columns] #Code checks if there is a sample in the table
if missing:
    sys.exit(f'These samples are not in the file: {missing}')

# keep only your samples, labeled by gene name
# (if a gene name appears twice, keep the more highly expressed copy)
counts['mean'] = counts[sample_ids].mean(axis=1) #temporary mean column
counts = counts.sort_values('mean', ascending=False).drop_duplicates('gene_name') #sort column by mean
counts = counts.set_index('gene_name')[sample_ids] #Only keeps the gene_name column, dropping the mean column

# remove genes with very low expression (mostly noise)
counts = counts[counts.mean(axis=1) >= min_count]

# ---------------------------------------------------------------
# STEP 3: Normalize
#   CPM = counts per million, which corrects for different sequencing depth
#   log2 shrinks the huge range so the plot is readable
# ---------------------------------------------------------------
cpm = counts.div(counts.sum(axis=0), axis=1) * 1e6 #totals sample and makes it equal to 1
log_cpm = np.log2(cpm + 1) #log-transforms the values

# ---------------------------------------------------------------
# STEP 4: Keep the most variable genes
# ---------------------------------------------------------------
top_genes = log_cpm.var(axis=1).nlargest(top_n).index #computes the variance and looks at the top number of genes
plot_data = log_cpm.loc[top_genes] #changes data table so its only those top genes

# ---------------------------------------------------------------
# STEP 5: Z-score each gene across samples
#   red = higher than that gene's average, blue = lower
# ---------------------------------------------------------------
sd = plot_data.std(axis=1).replace(0, 1) #divides each row by standard deviation
z = plot_data.sub(plot_data.mean(axis=1), axis=0).div(sd, axis=0) #gets mean for the row

# ---------------------------------------------------------------
# STEP 6: Color bar that shows which condition each sample belongs to
# ---------------------------------------------------------------
palette = dict(zip(groups, sns.color_palette('Set2', len(groups)))) #assigns color to each group
sample_to_group = {s: g for g, members in groups.items() for s in members} # reverse the dictionary so the key is the group name and the value is the condition
condition_colors = pd.Series(sample_to_group).map(palette).loc[sample_ids] # turns sample condition to color and puts them in order

# ---------------------------------------------------------------
# Change Label names
# ---------------------------------------------------------------
new_labels = {} #makes a dictionary for new labels because we did not want the SRR files as labels
for cond, members in groups.items(): #
    for n,s in enumerate(members, start=1):
        new_labels[s] = f"{cond} {n}"

z = z.rename(columns=new_labels)


# ---------------------------------------------------------------
# STEP 7: Draw the heat map (genes are clustered, samples stay in your order)
# ---------------------------------------------------------------
sns.set_theme(style='white', font_scale=0.85)
g = sns.clustermap(
    z,
    cmap='vlag',
    center=0,
    row_cluster=True,
    col_cluster=False,
    col_colors=condition_colors,
    figsize=(9, max(6, top_n * 0.18)),
    dendrogram_ratio=(0.16, 0.04),
    cbar_pos = (0.02, 0.85, 0.03, 0.12),
    cbar_kws={'label': 'Row Z-score'},
    xticklabels=True,
    yticklabels=True,
)
#g.fig.subplots_adjust(bottom=0.12)

g.ax_row_dendrogram.set_visible(False)
g.ax_heatmap.set_xlabel('Sample', fontsize = 14)
g.ax_heatmap.set_ylabel('Gene', fontsize = 14)
g.ax_heatmap.tick_params(axis='x', labelrotation=45)

title = ' vs '.join(groups)
g.fig.suptitle(f'Top {len(z)} most variable genes: {title}  (log2 CPM + 1, row-scaled)',
               y=0.97, fontsize=15)


# legend for the condition colors
# for cond, color in palette.items():
#     g.ax_col_dendrogram.bar(0, 0, color=color, label=cond, linewidth=0)
# g.ax_col_dendrogram.legend(loc='center', ncol=len(groups), frameon=False)

# ---------------------------------------------------------------
# STEP 8: Save next to the input file
# ---------------------------------------------------------------

plt.show()

g.savefig("heatmap.png", dpi=300, bbox_inches='tight')


print(f'Genes plotted: {len(z)}   Samples: {sample_ids}')