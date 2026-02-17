import matplotlib.pyplot as plt
import numpy as np
# Define basis vectors for the two atoms in the unit cell (A and B sublattices)
b1 = np.array([0, 0])
b2 = np.array([np.sqrt(3)/6, 1/2]) * 2.46 # Position of the second atom relative to the first
a1 = np.array([np.sqrt(3)/2, 1/2]) * 2.46  # Lattice constant for graphene is about 2.46 Angstroms
a2 = np.array([np.sqrt(3)/2, -1/2]) * 2.46
# Generate atomic coordinates for a small graphene sheet
n_x = 5 # Number of unit cells in x direction
n_y = 5 # Number of unit cells in y direction

atom_coords = []
for i in range(n_x):
    for j in range(n_y):
        # Position of the unit cell origin
        unit_cell_origin = i * a1 + j * a2
        # Add the two atoms in the unit cell
        atom_coords.append(unit_cell_origin + b1)
        atom_coords.append(unit_cell_origin + b2)

atom_coords = np.array(atom_coords)
# Plot the lattice vectors

plt.figure(figsize=(6, 6))
plt.quiver(0, 0, a1[0], a1[1], angles='xy', scale_units='xy', scale=1, color='r', label='a1')
plt.quiver(0, 0, a2[0], a2[1], angles='xy', scale_units='xy', scale=1, color='b', label='a2')

# Plot the atomic positions
plt.scatter(atom_coords[:, 0], atom_coords[:, 1], color='k', s=10)

# Define nearest neighbor vectors (assuming nearest neighbors are at a distance of 1.42 Angstroms)
# These are the vectors from an atom to its three nearest neighbors
nn_vectors = [
    np.array([1, 0]) * 1.42,
    np.array([-1/2, np.sqrt(3)/2]) * 1.42,
    np.array([-1/2, -np.sqrt(3)/2]) * 1.42
]

# Add lines connecting nearest neighbors
for i in range(len(atom_coords)):
    for j in range(i + 1, len(atom_coords)):
        # Calculate the distance between atoms i and j
        distance = np.linalg.norm(atom_coords[i] - atom_coords[j])
        # Define a tolerance for the distance to be considered a nearest neighbor bond
        tolerance = 0.1
        # Check if the distance is approximately the nearest neighbor distance (1.42 Angstroms)
        if np.isclose(distance, 1.42, atol=tolerance):
            # Draw a line between the two atoms
            plt.plot([atom_coords[i, 0], atom_coords[j, 0]],
                     [atom_coords[i, 1], atom_coords[j, 1]], 'k-', linewidth=0.5)

plt.xlabel('x (Angstroms)')
plt.ylabel('y (Angstroms)')
plt.title('Pristine Graphene Lattice and Atomic Positions')
plt.axis('equal')
plt.legend()
plt.grid(True)
plt.show()