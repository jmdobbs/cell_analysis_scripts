import os
import pandas as pd
import numpy as np
from sklearn.preprocessing import StandardScaler
import umap
import matplotlib.pyplot as plt

# User-defined output directory
output_dir = "output_plots_frac2_pOfTotal_alt"  # Change this to your desired directory
os.makedirs(output_dir, exist_ok=True)

# Load data
data = pd.read_csv('parameters.csv', encoding='latin-1')

# Standardize data (excluding 'Tomogram' column)
scaler = StandardScaler()
scaled_data = scaler.fit_transform(data.drop(columns=['Tomogram']))

umap_reducer = umap.UMAP(n_components=3, random_state=5108)
umap_embedding = umap_reducer.fit_transform(scaled_data)


for idx, color_column in enumerate(data.columns):
    if color_column == 'Tomogram':
        continue

    color_values = data[color_column]

    median_value = np.median(color_values)
    distance_from_median = np.abs(color_values - median_value)

    sorted_indices = np.argsort(distance_from_median)


    plt.figure(figsize=(10, 7))
    scatter = plt.scatter(
        umap_embedding[sorted_indices, 0], umap_embedding[sorted_indices, 1], 
        c=color_values[sorted_indices], cmap="coolwarm", s=200, marker="o"
    )

    plt.title(f"UMAP Projection Colored by {color_column}", fontsize=14, fontweight="bold")
    #plt.xlabel("UMAP Dimension 1", fontsize=12)
    #plt.ylabel("UMAP Dimension 2", fontsize=12)


    cbar = plt.colorbar(scatter)
 

  
    output_path = os.path.join(output_dir, f"umap_plot_{idx}.tif")
    plt.savefig(output_path, dpi=300, bbox_inches="tight", transparent=True)
    plt.close() 

    print(f"Saved: {output_path}")
