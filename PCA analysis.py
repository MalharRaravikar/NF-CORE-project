# Code given by ChatGPT
import pandas as pd
import numpy as np
from sklearn.decomposition import PCA
import matplotlib.pyplot as plt
from sklearn.metrics import pairwise_distances

# Adding the sys.argv so I can run configurations. This is to prevent hardcoding
import sys
filename1 = "/Users/malhar/PycharmProjects/PythonProject/Final_Project_folder/NF-CORE_project/RNAseq_outputs/salmon.merged.gene_counts.tsv"
filename = sys.argv[1]

# reads the CSV
df = pd.read_csv(filename,sep="\t")

# Extract sample columns; Name contains gene IDs
sample_cols = [c for c in df.columns if c != "Name"] #Gets the names from column 1
tpm = df[sample_cols].apply(pd.to_numeric, errors="coerce").fillna(0) #if no name is present, fills NA

# Filter low-expression genes
keep = (tpm > 1).sum(axis=1) >= 2 # Finds which genes have a tpm value above 1 in at least 2 samples
tpm_filtered = tpm.loc[keep] #only keeps those genes and discards the low-expressing ones

# Log2-transform TPM
# Transpose so rows = samples, columns = genes
X = np.log2(tpm_filtered + 1).T #converts to a log scale and transposes the matrix
# Run PCA
pca = PCA(n_components=5) # runs the PCA for the first 5 components
scores = pca.fit_transform(X) # Runs the PCA on X by learning the principal components and then projecting the samples


# Print variance explained by each PC
print("Explained variance (%):") #this is just a header for non-graph return.
print(np.round(pca.explained_variance_ratio_ * 100, 2)) #returns the portion of PCA as a percentage to 2 decimal points.
# Plot the first two principal components
plt.figure(figsize=(9, 6)) #Makes the figure size
plt.scatter(scores[:, 0], scores[:, 1]) #Adds each sample point onto the graph
for i, sample in enumerate(sample_cols): #Adds the name of each sample next to its corresponding dot
    plt.annotate(sample,(scores[i, 0], scores[i, 1]),fontsize=7)

plt.xlabel(f"PC1 ({pca.explained_variance_ratio_[0]*100:.1f}%)") #Adds a x-axis

plt.ylabel(f"PC2 ({pca.explained_variance_ratio_[1]*100:.1f}%)") #Adds a y-axis

plt.title("PCA of log2(TPM + 1) expression") #adds a title

plt.tight_layout() #adjusts the spacing

plt.show() #returns the graph so we can see




# OUTLIER = WT_p18_1
# Given by ChatGPT using the Euclidean distance formula.
# Not hardcoded in the code


# Code by ChatGPT for PCA without outliers


# 1. Load expression data
df = pd.read_csv(filename,sep="\t") #reads CSV

# Clean column names
df.columns = (df.columns.astype(str).str.replace("\ufeff", "", regex=False).str.strip())

sample_cols = [c for c in df.columns if c != "Name"] #saves genes name

tpm = df[sample_cols].apply(pd.to_numeric, errors="coerce").fillna(0) #look at only columns and convert to numbers

#filter low expressing genes
keep = (tpm > 1).sum(axis=1) >= 2 #identify genes with more than 1 tpm for at least 2 samples

tpm_filtered = tpm.loc[keep] # remove genes that are low expressing

# Log2 transformation
X = np.log2(tpm_filtered + 1).T # convert to a log scale

# Initial PCA
pca_initial = PCA(n_components=2) # PCA model for two principal components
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

outlier_results.to_csv("PCA_outlier_detection.csv",index=False) # Saves the name of outlier to a new CSV.

#Remove outliers:
remaining_samples = [s for s in sample_cols if s not in outliers]

tpm_clean = tpm[remaining_samples] # new list without the outlier

print("\nSamples before removal:", len(sample_cols)) # Prints out how many samples before and after outlier removal
print("Samples removed:", len(outliers))
print("Samples remaining:", len(remaining_samples))

# Filter genes
keep = (tpm_clean > 1).sum(axis=1) >= 2 # similar to last time this block of code keeps only the genes that are expressed
tpm_filtered = tpm_clean.loc[keep]
X_clean = np.log2(tpm_filtered + 1).T

# 5. Run PCA
pca = PCA(n_components=min(5, X_clean.shape[0], X_clean.shape[1])) #get PCA ready

scores = pca.fit_transform(X_clean) #run the PCA

print("Samples:", len(remaining_samples)) #returns the number of samples for our reference
print("Genes retained:", int(keep.sum())) # returns the number of genes in the samples
print("Variance explained (%):",np.round(pca.explained_variance_ratio_ * 100, 2)) # prints the variances as percentages to two decimal points

# 6. Save sample coordinates
scores_df = pd.DataFrame(scores[:, :2],columns=["PC1", "PC2"],index=remaining_samples) # makes a dataframe with the PCA coordinates
scores_df.index.name = "Sample" # names the column
scores_df.to_csv("PCA_sample_scores_no_outlier.csv") #saves to a new CSV file

# 7. Save explained variance
variance_df = pd.DataFrame({"Component": [f"PC{i}" for i in range(1, 6)],"Explained_variance_percent":pca.explained_variance_ratio_ * 100}) #dataframe for variance

variance_df.to_csv("PCA_explained_variance_no_outlier.csv",index=False) # saves variance

# 8. Define sample groups
def group_for(sample):
    return "WT" if sample.startswith("WT_") else "LiY"

def time_for(sample):
    return "L1" if "_L1_" in sample else "p18"

colors = {"WT": "tab:blue", "LiY": "tab:orange"} #Define color for the graph
markers = {"L1": "o", "p18": "^"} #Define shape for the graph

# 9. Plot PCA
fig, ax = plt.subplots(figsize=(9, 6.5)) #start the plot

for group in ["WT", "LiY"]:
    for timepoint in ["L1", "p18"]:
        idx = [i for i, s in enumerate(remaining_samples) #identify samples in each category
            if group_for(s) == group
            and time_for(s) == timepoint]

        if not idx:
            continue

        ax.scatter( # plot the samples
            scores[idx, 0], #PC1 samples
            scores[idx, 1], #PC2 samples
            label=f"{group}, {timepoint}", #legends
            color=colors[group], #colors
            marker=markers[timepoint], #shape
            s=75, #size of markers
            alpha=0.85,
            edgecolor="black", #edge of shape
            linewidth=0.4 #border width
        )

        for i in idx: # gives each point a name
            ax.annotate(
                remaining_samples[i],
                (scores[i, 0], scores[i, 1]),
                xytext=(4, 3),
                textcoords="offset points",
                fontsize=7
            )

ax.set_xlabel(f"PC1 ({pca.explained_variance_ratio_[0]*100:.1f}%)") # sets a label for the x axis

ax.set_ylabel(f"PC2 ({pca.explained_variance_ratio_[1]*100:.1f}%)") # label for y-axis

ax.set_title("PCA of log2(TPM + 1) expression (excluding outliers)") #gives title to graph

ax.axhline(0, color="gray", linewidth=0.6, alpha=0.5) # details for the axis lines
ax.axvline(0, color="gray", linewidth=0.6, alpha=0.5)
ax.legend(frameon=False)

fig.tight_layout() # adjusts spacing
fig.savefig("PCA_TPM_plot_no_outlier.png",dpi=200,bbox_inches="tight") #saves graph
plt.show() #shows graph
