# joe dobbs 2023-01-01
# with help from Rasmus and Marie

# efficiency is proportional to tomos x particles^2, so more tomos is no problem but lots of particles per tomo is tough (with 5000 per tomo, it takes 15 minutes each).

import pandas as pd
import numpy as np
import starfile
from scipy.spatial.transform import Rotation as R


# Write out distances to the following file:
output_file = 'untreated_polysomes_distances_hist.txt'

# Read relion star file
df = starfile.read('subtomo_5apx_b100.star')
is_this_an_old_type_starfile='yes'

# Define your angstroms per pixel conversion factor
angstroms_per_pixel = 5  

# Define your box size
box = 100

# Define your polysome separation distance (in angstroms)
distance_threshold = 80

# Define your transformation values in angstroms
x_entry_angstroms = 348
y_entry_angstroms = 251.8
z_entry_angstroms = 257

x_exit_angstroms = 314.8
y_exit_angstroms = 237.2
z_exit_angstroms = 176.7















# due to the different definition in chimera, which relates the coordinate from the bottom left corner, and the tomo coordinate which has the coordinate and the center of the box, you have to subtract half the box size from these values

tx_entry_angstroms = x_entry_angstroms - (box*angstroms_per_pixel/2)
ty_entry_angstroms = y_entry_angstroms - (box*angstroms_per_pixel/2)
tz_entry_angstroms = z_entry_angstroms - (box*angstroms_per_pixel/2)

tx_exit_angstroms = x_exit_angstroms - (box*angstroms_per_pixel/2)
ty_exit_angstroms = y_exit_angstroms - (box*angstroms_per_pixel/2)
tz_exit_angstroms = z_exit_angstroms - (box*angstroms_per_pixel/2)

# Function to transform coordinates for a single row
def transform_row(row):
    origin_x = row.get('rlnOriginX', 0)
    origin_y = row.get('rlnOriginY', 0)
    origin_z = row.get('rlnOriginZ', 0)
    
    if is_this_an_old_type_starfile == 'yes':
        x = (row['rlnCoordinateX'] - origin_x) * angstroms_per_pixel
        y = (row['rlnCoordinateY'] - origin_y) * angstroms_per_pixel
        z = (row['rlnCoordinateZ'] - origin_z) * angstroms_per_pixel
    
    if is_this_an_old_type_starfile == 'no':
        x = row['rlnCoordinateX'] * angstroms_per_pixel - row['rlnOriginXAngst']
        y = row['rlnCoordinateY'] * angstroms_per_pixel - row['rlnOriginYAngst']
        z = row['rlnCoordinateZ'] * angstroms_per_pixel - row['rlnOriginZAngst']
   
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



# Initialize a list to store distances
all_distances = []

# Function to compute distances for a specific micrograph
def compute_distances_for_micrograph(group_df):
    distances = []

    for idx, row in group_df.iterrows():
        min_distance = None

        for other_idx, other_row in group_df.iterrows():
            if idx != other_idx:
                # Calculate the distance between exit and entry sites
                distance_exit_entry = np.sqrt(
                    (row['X_exit'] - other_row['X_entry'])**2 +
                    (row['Y_exit'] - other_row['Y_entry'])**2 +
                    (row['Z_exit'] - other_row['Z_entry'])**2
                )

                # Update min_distance if a closer entry site is found
                if min_distance is None or distance_exit_entry < min_distance:
                    min_distance = distance_exit_entry

        distances.append(min_distance)

    return distances

# Group the DataFrame by 'rlnMicrographName'
grouped = df.groupby('rlnMicrographName')

# Iterate through each group (micrograph)
for micrograph_name, group_df in grouped:
    distances = compute_distances_for_micrograph(group_df)
    all_distances.extend(distances)


# Count of distances less than distance_threshold
count_less_than_threshold = 0
# Count distances less than distance_threshold
count_less_than_threshold += sum(1 for distance in distances if distance < distance_threshold)


# Write the distances to a text file
with open(output_file, 'w') as file:
    for distance in all_distances:
        file.write(f'{distance}\n')

print(f'Distances have been written to {output_file}')
print(f'Number of distances less than {distance_threshold}: {count_less_than_threshold}')
