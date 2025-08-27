# joe dobbs 2023-07-04
# computes the volumes based on convex hull of all points in each tomogram in a relion3 star file

import numpy as np
from scipy.spatial import ConvexHull
import starfile

# === INPUTS ===
INPUT_FILE = 'particles.star'
output_filename = 'segmentation_volumes.txt'

Apx = 10  # voxel size in Ångströms per pixel
output_in_micrometers = True  # Set to False to keep output in cubic pixels

# === CONVERSION FACTOR ===
if output_in_micrometers:
    angstrom_to_micrometer = 1e-4  # 1 Å = 1e-4 µm
    voxel_volume_micrometer = (Apx ** 3) * (angstrom_to_micrometer ** 3)
else:
    voxel_volume_micrometer = 1.0  # no conversion, cubic pixels

# === LOAD STAR FILE ===
star_data = starfile.read(INPUT_FILE)
star = star_data["particles"] if isinstance(star_data, dict) else star_data

# === COLUMN NAMES ===
x_column = 'rlnCoordinateX'
y_column = 'rlnCoordinateY'
z_column = 'rlnCoordinateZ'
micrograph_column = 'rlnMicrographName'

# === EXTRACT COORDINATES ===
x_values = star[x_column].values
y_values = star[y_column].values
z_values = star[z_column].values
micrograph_names = star[micrograph_column].values

# === ORGANIZE POINTS ===
points = np.array([[x, y, z, name] for x, y, z, name in zip(x_values, y_values, z_values, micrograph_names)])

# === COMPUTE VOLUMES ===
def compute_convex_hull_volume(points):
    hull = ConvexHull(points)
    return hull.volume

vols = []
unique_names = np.unique(points[:, 3])

for name in unique_names:
    name_points = np.array(points[points[:, 3] == name][:, 0:3], dtype=float)
    if name_points.shape[0] < 4:
        print(f"{name}: not enough points for a 3D convex hull (need ≥ 4), skipping.")
        continue
    convex_hull_volume = compute_convex_hull_volume(name_points)
    volume = convex_hull_volume * voxel_volume_micrometer
    vols.append((name, volume))
    print(f"{name}: {volume:.6f} {'µm³' if output_in_micrometers else 'cubic pixels'}")

# === WRITE TO FILE ===
with open(output_filename, 'w') as file:
    for name, volume in vols:
        unit = "µm³" if output_in_micrometers else "cubic pixels"
        file.write(f"{name}: {volume:.6f} {unit}\n")
