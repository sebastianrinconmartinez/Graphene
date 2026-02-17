#!/usr/bin/env python3
"""
Graphene 10x5 supercell
Random inner atom lifted by h = 0.05 nm
QE input file generator (Ubuntu-ready)
"""

import numpy as np
import random

# ----------------------------
# 1. Physical parameters
# ----------------------------
a = 2.46                  # Lattice constant (Å)
bond_length = 1.42        # C–C distance (Å)
h = 0.5                   # Height displacement = 0.05 nm = 0.5 Å
border_potential = 0.05   # eV (50 meV) -> declared, not used yet

# ----------------------------
# 2. Supercell size
# ----------------------------
nx, ny = 10, 5
nat = 2 * nx * ny

# ----------------------------
# 3. Lattice vectors (your exact definition)
# ----------------------------
a1 = np.array([a/(2*np.sqrt(3))*3,  a/(2*np.sqrt(3))*np.sqrt(3), 0])
a2 = np.array([a/(2*np.sqrt(3))*3, -a/(2*np.sqrt(3))*np.sqrt(3), 0])
a3 = np.array([0, 0, 25])

A1 = a1 * nx
A2 = a2 * ny
A3 = a3

# ----------------------------
# 4. Basis (graphene)
# ----------------------------
basis = [
    np.array([0, 0, 0]),
    np.array([bond_length, 0, 0])
]

# ----------------------------
# 5. Build atomic positions
# ----------------------------
positions = []

for i in range(nx):
    for j in range(ny):
        R = i * a1 + j * a2
        for b in basis:
            positions.append(R + b)

positions = np.array(positions)

# ----------------------------
# 6. Identify "inner" atoms
#    (exclude atoms closer than second-neighbor distance to borders)
# ----------------------------
second_neighbor_cutoff = np.sqrt(3) * bond_length

xmin, ymin = positions[:,0].min(), positions[:,1].min()
xmax, ymax = positions[:,0].max(), positions[:,1].max()

inner_indices = []

for idx, r in enumerate(positions):
    if (r[0] - xmin > second_neighbor_cutoff and
        xmax - r[0] > second_neighbor_cutoff and
        r[1] - ymin > second_neighbor_cutoff and
        ymax - r[1] > second_neighbor_cutoff):
        inner_indices.append(idx)

# ----------------------------
# 7. Pick ONE random inner atom
# ----------------------------
chosen_atom = random.choice(inner_indices)
positions[chosen_atom][2] += h   # lift atom in z

print(f"Chosen atom index: {chosen_atom}")
print(f"Height displacement: {h} Å")

# ----------------------------
# 8. Write Quantum ESPRESSO input
# ----------------------------
with open("graphene_10x10_random_wrist.in", "w") as f:
    f.write(f"""&control
    calculation = 'scf'
    restart_mode = 'from_scratch'
    pseudo_dir = './pseudo/'
    outdir = './tmp/'
    prefix = 'graphene_random'
    verbosity = 'high'
/

&system
    ibrav = 0
    nat = {nat}
    ntyp = 1
    ecutwfc = 50
    ecutrho = 400
/

&electrons
    conv_thr = 1.0d-8
    mixing_beta = 0.7
/

ATOMIC_SPECIES
 C 12.0107 C.pbe-n-kjpaw_psl.1.0.0.UPF

CELL_PARAMETERS angstrom
 {A1[0]:.6f} {A1[1]:.6f} {A1[2]:.6f}
 {A2[0]:.6f} {A2[1]:.6f} {A2[2]:.6f}
 {A3[0]:.6f} {A3[1]:.6f} {A3[2]:.6f}

K_POINTS automatic
 2 2 1  0 0 0

ATOMIC_POSITIONS angstrom
""")

    for r in positions:
        f.write(f"C {r[0]:.6f} {r[1]:.6f} {r[2]:.6f}\n")

print("QE input file written: graphene_10x10_random_wrist.in")
print("Border potential declared:", border_potential, "eV (not applied yet)")
