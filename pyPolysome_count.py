# joe dobbs 2023-01-01
# with help from Rasmus and Marie

# efficiency is proprotional to tomos x particles^2, so more tomos is no problem but lots of particles per tomo is tough (with 5000 per tomo, it takes 15 minutes each).

import pandas as pd
import numpy as np
import starfile
from scipy.spatial.transform import Rotation as R



# IMPORTANT: DOES NOT CONSIDER SHIFTS!! IF YOU WANT TO USE THIS, I RECOMMEND 
# USING relion_star_downgrade TO DOWNGRADE THE STARFILE TO RELION3 AND UPDATE THE COORDINATES SO THAT SHIFTS ARE CONSIDERED



output_file='20241127_hist.txt'

# Read relion 3 star file
df = starfile.read('subtomo_5apx_b100.star')

# Define your angstroms per pixel conversion factor
angstroms_per_pixel = 5  # Adjust this valuey

# Define your box size
box = 100

# Define your polysome separation distance (in angstroms)
distance_threshold = 80

# Define your transformation values in angstroms
x_entry_angstroms = 361.8
y_entry_angstroms = 253.2
z_entry_angstroms = 249

x_exit_angstroms = 314.8
y_exit_angstroms = 237.2
z_exit_angstroms = 176.7














# due to the different definition in chimera, which relates the coordinate from the bottom left corner, and the coordinate which has the coordinate and the center of the box, you have to subtract half the box size from these values

tx_entry_angstroms = x_entry_angstroms - (box*angstroms_per_pixel/2)
ty_entry_angstroms = y_entry_angstroms - (box*angstroms_per_pixel/2)
tz_entry_angstroms = z_entry_angstroms - (box*angstroms_per_pixel/2)

tx_exit_angstroms = x_exit_angstroms - (box*angstroms_per_pixel/2)
ty_exit_angstroms = y_exit_angstroms - (box*angstroms_per_pixel/2)
tz_exit_angstroms = z_exit_angstroms - (box*angstroms_per_pixel/2)

# Function to transform coordinates for a single row
def transform_row(row):
    x = row['rlnCoordinateX'] * angstroms_per_pixel
    y = row['rlnCoordinateY'] * angstroms_per_pixel
    z = row['rlnCoordinateZ'] * angstroms_per_pixel
    rotation = row['rlnAngleRot']
    tilt = row['rlnAngleTilt']
    psi = row['rlnAnglePsi']

    # Create rotation matrices for "Entry" and "Exit"
    R_entry = R.from_euler('ZYZ', [rotation, tilt, psi], degrees=True)
    R_exit = R.from_euler('ZYZ', [rotation, tilt, psi], degrees=True)

    # Apply the rotation to the shifts
    shift_entry = np.array([tx_entry_angstroms, ty_entry_angstroms, tz_entry_angstroms])
    shift_exit = np.array([tx_exit_angstroms, ty_exit_angstroms, tz_exit_angstroms])

    shift_entry_rotated = R_entry.apply(shift_entry, inverse=True)
    shift_exit_rotated = R_exit.apply(shift_exit, inverse=True)

    # Apply the rotated shifts to the original coordinates
    x_entry_transformed = x + shift_entry_rotated[0]
    y_entry_transformed = y + shift_entry_rotated[1]
    z_entry_transformed = z + shift_entry_rotated[2]

    x_exit_transformed = x + shift_exit_rotated[0]
    y_exit_transformed = y + shift_exit_rotated[1]
    z_exit_transformed = z + shift_exit_rotated[2]

    # Return the transformed coordinates for this row
    return {
        'X_entry': x_entry_transformed,
        'Y_entry': y_entry_transformed,
        'Z_entry': z_entry_transformed,
        'X_exit': x_exit_transformed,
        'Y_exit': y_exit_transformed,
        'Z_exit': z_exit_transformed
    }

# Apply the transformation to every row in the DataFrame
transformed_data = df.apply(transform_row, axis=1)

# Create a new DataFrame with entry and exit coordinate titles as column headers
entry_exit_df = pd.DataFrame(transformed_data.tolist())

# Concatenate the new DataFrame with the original DataFrame
df = pd.concat([df, entry_exit_df], axis=1)

print(df)



# Initialize a dictionary to store chains for each rlnMicrographName
chains_by_micrograph = {}

#Function to find chains for a specific micrograph
def find_chains_for_micrograph(group_df):

    labels = {}
    partners = {}
    current_label = 0

    for idx, row in group_df.iterrows():
        if idx not in labels:
            labels[idx] = current_label
            current_label += 1
        
        for other_idx, other_row in group_df.iterrows():
            if idx != other_idx:
                # Calculate the distance between exit and entry sites
                distance_exit_entry = np.sqrt(
                    (row['X_exit'] - other_row['X_entry'])**2 +
                    (row['Y_exit'] - other_row['Y_entry'])**2 +
                    (row['Z_exit'] - other_row['Z_entry'])**2
                )
                
                # Check if entry and exit sites are within the distance threshold
                if distance_exit_entry < distance_threshold:
                    if other_idx not in labels:
                        labels[other_idx] = current_label
                        current_label += 1
                    partners.setdefault(labels[idx], []).append(labels[other_idx])
                    partners.setdefault(labels[other_idx], []).append(labels[idx])


    # Function to traverse and connect labels, removing duplicates
    def traverse(label):
        visited.add(label)
        chain.append(label)
        if label in partners:
            for partner in partners[label]:
                if partner not in visited and partner not in chain:
                    traverse(partner)
    
    # Find chains using depth-first search (DFS)
    visited = set()
    chains = []
    
    for label in labels.values():
        if label not in visited:
            chain = []
            traverse(label)
            chains.append(chain)
    
    return chains

# Group the DataFrame by 'rlnMicrographName'
grouped = df.groupby('rlnMicrographName')

# Iterate through each group (micrograph)
for micrograph_name, group_df in grouped:
    chains_by_micrograph[micrograph_name] = find_chains_for_micrograph(group_df)
    print(micrograph_name, " done")

# Count the number of occurrences of each chain length for each micrograph
chain_length_counts = {}

for micrograph_name, chains in chains_by_micrograph.items():
    chain_length_counts[micrograph_name] = {}
    
    for chain in chains:
        chain_length = len(chain)
        chain_length_counts[micrograph_name][chain_length] = chain_length_counts[micrograph_name].get(chain_length, 0) + 1


# Create a dictionary to store data for each micrograph
micrograph_data = {}

# Create a set to store all unique chain lengths
unique_chain_lengths = set()

for micrograph_name, counts in chain_length_counts.items():
    # Collect all unique chain lengths
    unique_chain_lengths.update(counts.keys())

# Sort the unique chain lengths in ascending order
sorted_chain_lengths = sorted(unique_chain_lengths, key=int)

for micrograph_name, counts in chain_length_counts.items():
    # Create a dictionary to store data for the current micrograph
    micrograph_data[micrograph_name] = {}

    for chain_length in sorted_chain_lengths:
        # Get the count of this chain length for the current micrograph
        count = counts.get(chain_length, 0)

        # Store the count in the dictionary
        micrograph_data[micrograph_name][chain_length] = count

# Create a DataFrame from the dictionary
df = pd.DataFrame(micrograph_data).T.fillna(0).astype(int)

df.index.name = 'Tomogram'

# Write the DataFrame to a CSV file
df.to_csv('oldversion_chain_lengths.csv')
