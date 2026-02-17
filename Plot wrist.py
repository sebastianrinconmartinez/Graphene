import numpy as np
import matplotlib.pyplot as plt

# -----------------------------
# 1. Lattice parameters
# -----------------------------
a = 2.46
bond_length = 1.42
nx, ny = 10, 5

a1 = np.array([a/(2*np.sqrt(3))*3,  a/(2*np.sqrt(3))*np.sqrt(3), 0])
a2 = np.array([a/(2*np.sqrt(3))*3, -a/(2*np.sqrt(3))*np.sqrt(3), 0])

basis = [
    np.array([0, 0, 0]),
    np.array([bond_length, 0, 0])
]

# -----------------------------
# 2. Build lattice
# -----------------------------
positions = []
for i in range(nx):
    for j in range(ny):
        R = i*a1 + j*a2
        for b in basis:
            positions.append(R + b)

positions = np.array(positions)

# -----------------------------
# 3. Choose one interior atom and lift it
# -----------------------------
z_lift = 0.5  # Å = 0.05 nm

x_min, x_max = positions[:,0].min(), positions[:,0].max()
y_min, y_max = positions[:,1].min(), positions[:,1].max()

margin = 2.0  # keeps second neighbors inside
inner_atoms = [
    i for i, (x, y, _) in enumerate(positions)
    if (x_min + margin < x < x_max - margin) and
       (y_min + margin < y < y_max - margin)
]

lifted = np.random.choice(inner_atoms)
positions[lifted, 2] = z_lift

# -----------------------------
# 4. Plot atoms
# -----------------------------
fig = plt.figure()
ax = fig.add_subplot(projection='3d')

ax.scatter(
    positions[:,0],
    positions[:,1],
    positions[:,2],
    s=20
)

# Highlight lifted atom
ax.scatter(
    positions[lifted,0],
    positions[lifted,1],
    positions[lifted,2],
    s=100
)

# -----------------------------
# 5. Draw bonds (nearest neighbors)
# -----------------------------
cutoff = 1.1 * bond_length  # distance threshold

for i in range(len(positions)):
    for j in range(i+1, len(positions)):
        d = np.linalg.norm(positions[i] - positions[j])
        if d < cutoff:
            ax.plot(
                [positions[i,0], positions[j,0]],
                [positions[i,1], positions[j,1]],
                [positions[i,2], positions[j,2]],
                linewidth=0.8
            )

# -----------------------------
# 6. Labels
# -----------------------------
ax.set_xlabel("x (Å)")
ax.set_ylabel("y (Å)")
ax.set_zlabel("z (Å)")
ax.set_title("Graphene lattice with one lifted atom")

plt.show()
