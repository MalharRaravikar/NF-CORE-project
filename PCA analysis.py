# Import files necessary for this code
import pandas as pd
import numpy as np
from sklearn.decomposition import PCA
import matplotlib.pyplot as plt
from sklearn.metrics import pairwise_distances
from pathlib import Path
from Input_file import get_args

# Getting data from the configuration file
args = get_args()
outdir = Path(args.outdir)
outdir.mkdir(parents=True, exist_ok=True)

# 1. Load expression data
df = pd.read_csv(args.counts_file, sep="\t", index_col=0)   # first column (gene_id) becomes the row labels
df = df.select_dtypes(include="number")              # keeps only numeric columns -> the SRR samples
sample_cols = list(df.columns)                    # now only SRR columns

# Clean column names
df.columns = (df.columns.astype(str).str.replace("\ufeff", "", regex=False).str.strip())

sample_cols = [c for c in df.columns if c != "Name"] #saves genes name

tpm = df[sample_cols].apply(pd.to_numeric, errors="coerce").fillna(0) #look at only columns and convert to numbers

# Log2 transformation
X = np.log2(tpm + 1).T # convert to a log scale

# Initial PCA
pca_initial = PCA(n_components=args.outlier_pcs) # PCA model for two principal components
initial_scores = pca_initial.fit_transform(X) # perform PCA

# Detect outliers:
# Calculate pairwise Euclidean distances
distances = pairwise_distances(initial_scores) # Uses a built in package to calculate the Euclidean distance

# Ignore distance of each sample to itself
np.fill_diagonal(distances, np.inf) # Compares each point to the closest point, not itself

# Find nearest-neighbor distance for each sample
nearest_distances = distances.min(axis=1) #find the closest point to each point

# Sort distances from largest to smallest
sorted_indices = np.argsort(nearest_distances)[::-1]

# Get the largest and second-largest distances
largest_distance = nearest_distances[sorted_indices[0]]
second_largest = nearest_distances[sorted_indices[1]]

# Define adaptive threshold
threshold = 3 * second_largest # Any point thats more than 3 times farther than the 2nd closest will get marked as the outlier.

# Identify outlier automatically
if largest_distance > threshold:

    outlier_indices = [sorted_indices[0]] #Adds the 1 outlier to a list

else:

    outlier_indices = [] #If no outlier found, list is empty

outliers = [sample_cols[i] for i in outlier_indices] # separates all the outliers

# Print outlier detection results
print("Largest distance:", round(largest_distance, 2))
print("Second-largest distance:", round(second_largest, 2))
print("Outlier threshold:", round(threshold, 2))

print("\nDetected outliers:")

if len(outliers) > 0: #Only to print out what outlier we found
    for sample in outliers:
        print(sample)
else:
    print("No outliers detected.")


# Save outlier detection results
outlier_results = pd.DataFrame({"Sample": sample_cols,"Nearest_neighbor_distance": nearest_distances,"Outlier": [s in outliers for s in sample_cols]})

outlier_results.to_csv(outdir/"PCA_outlier_detection.csv",index=False) # Saves the name of outlier to a new CSV.

#Remove outliers:
remaining_samples = [s for s in sample_cols if s not in outliers]

tpm_clean = tpm[remaining_samples] # new list without the outlier

print("\nSamples before removal:", len(sample_cols)) # Prints out how many samples before and after outlier removal
print("Samples removed:", len(outliers))
print("Samples remaining:", len(remaining_samples))

# Filter genes
keep = (tpm_clean > args.pca_min_expr).sum(axis=1) >= args.pca_min_samples # similar to last time this block of code keeps only the genes that are expressed
tpm_filtered = tpm_clean.loc[keep]
X_clean = np.log2(tpm_filtered + 1).T

# 5. Run PCA
pca = PCA(n_components=min(args.n_components, X_clean.shape[0], X_clean.shape[1])) #get PCA ready

scores = pca.fit_transform(X_clean) #run the PCA

print("Samples:", len(remaining_samples)) #returns the number of samples for our reference
print("Genes retained:", int(keep.sum())) # returns the number of genes in the samples
print("Variance explained (%):",np.round(pca.explained_variance_ratio_ * 100, 2)) # prints the variances as percentages to two decimal points

# 6. Save sample coordinates
scores_df = pd.DataFrame(scores[:, :2],columns=["PC1", "PC2"],index=remaining_samples) # makes a dataframe with the PCA coordinates
scores_df.index.name = "Sample" # names the column
scores_df.to_csv(outdir/"PCA_sample_scores_no_outlier.csv") #saves to a new CSV file

# 7. Save explained variance
variance_df = pd.DataFrame({"Component": [f"PC{i}" for i in range(1, len(pca.explained_variance_ratio_) + 1)],"Explained_variance_percent":pca.explained_variance_ratio_ * 100}) #dataframe for variance

variance_df.to_csv(outdir/"PCA_explained_variance_no_outlier.csv",index=False) # saves variance

#8. Define sample groups from the command line (Name=sample1,sample2,...)

sample_to_group =  args.sample_to_group
# for arg in sys.argv[2:]:
#     if ":" not in arg:
#         sys.exit(f"Bad group argument '{arg}': expected name:s1,s2,s3")
#     name, members = arg.split(":", 1)
#     for s in members.split(","):
#         sample_to_group[s.strip()] = name
#
# missing = [s for s in sample_to_group if s not in sample_cols]
# if missing:
#     sys.exit(f"These samples are not in the counts file: {missing}")

def group_for(sample):
    return sample_to_group.get(sample, "unassigned")   # anything not listed gets flagged

group_names = list(dict.fromkeys(sample_to_group.values()))   # keeps the order you typed
if any(s not in sample_to_group for s in remaining_samples):
    group_names.append("unassigned")

palette = plt.cm.tab10.colors
colors = {g: palette[i % 10] for i, g in enumerate(group_names)}

sample_to_group = args.sample_to_group


# 9. Plot PCA

fig, ax = plt.subplots(figsize=(9, 6.5))                       # start the plot

for group in group_names: #ocLDL then control
    idx = [i for i, s in enumerate(remaining_samples) if group_for(s) == group]   # samples in this group
    if not idx:
        continue

    ax.scatter(scores[idx, 0],               #Plots the points                   # PC1
               scores[idx, 1],                                  # PC2
               label=group,                                     # legend entry
               color=colors[group],
               s=75,                                            # marker size
               alpha=0.85, #makes the dots a bit transparent
               edgecolor="black",
               linewidth=0.4)

    for i in idx:                                               # label each point with its sample name
        ax.annotate(remaining_samples[i],
                    (scores[i, 0], scores[i, 1]), #The point that needs to be labelled
                    xytext=(4, 3), #Where the name should be relative to dot
                    textcoords="offset points",
                    fontsize=7)

# Axis labels as PC1 and PC2 with the % rounded to 0.1
ax.set_xlabel(f"PC1 ({pca.explained_variance_ratio_[0]*100:.1f}%)")
ax.set_ylabel(f"PC2 ({pca.explained_variance_ratio_[1]*100:.1f}%)")

#Labels Title
ax.set_title("PCA of log2(TPM + 1) expression")

#Adds a reference line at 0 on each axis
ax.axhline(0, color="gray", linewidth=0.6, alpha=0.5)
ax.axvline(0, color="gray", linewidth=0.6, alpha=0.5)

#Shows legend (groups) colorcoded
ax.legend(frameon=False)

fig.tight_layout() #Adjusts spacing
fig.savefig(outdir/"PCA_TPM_plot_no_outlier.png", dpi=200, bbox_inches="tight") #Saves figure as a separate file
plt.show() #Shows plot