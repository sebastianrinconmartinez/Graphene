#!/usr/bin/env python3
"""Generate Quantum Espresso input file for 10x10 graphene superlattice"""
import numpy as np
import matplotlib.pyplot as plt
a=2.46 #Constant
bond_length=1.42 #Distance between atoms
nx, ny = 10, 5 #100 atoms. There are more cells in x direction
nat = 2*nx*ny #number of atoms
print(f"Creating supercell with {nat} atoms")
a1 = np.array([a/(2*np.sqrt(3))*3, a/(2*np.sqrt(3))*np.sqrt(3),0]) 
a2 = np.array([a/(2*np.sqrt(3))*3, -a/(2*np.sqrt(3))*np.sqrt(3),0]) #Lattice values
a3 = np.array([0,0,25])
basis = [np.array([0,0,0]),
         np.array([bond_length, 0,0])
]
positions= [] 
for i in range(nx):
    for j in range(ny):
        R = i*a1 + j*a2
        for b in basis:
            positions.append(R + b)
#Graphene superlattice is done
positions = np.array(positions)
fig, ax = plt.subplots(figsize=(14,8))#Create the plot
ax.scatter(positions[:,0], positions[:,1], c="#042a50", s=100, edgecolors='black', linewidth=1.5, zorder=3, label='Carbon atoms')#Plot atoms
#Draw bonds (connections)
for i, pos1 in enumerate(positions):
    for j, pos2 in enumerate(positions):
        if i<j: #avoid double conunting
            distance = np.linalg.norm(pos1-pos2)
            if distance < bond_length*1.1: #slightly larger for catching all bonds
                ax.plot([pos1[0], pos2[0]], [pos1[1], pos2[1]],
                        'gray', linewidth=1.5, alpha=0.6, zorder=1)
                
#Draw a supercell box
# ... (after generating positions)

# 1. Define Supercell Vectors A1 and A2 (same definition as in QE input)
A1=a1*nx
A2=a2*ny
A3=a3 # Not used for 2D plot, but for completeness

# 2. Define the four corners of the supercell parallelogram
# Corner 1: (0, 0)
P0 = np.array([0, 0])
# Corner 2: A1
P1 = A1[:2] # [0] and [1] components
# Corner 3: A1 + A2
P2 = (A1 + A2)[:2]
# Corner 4: A2
P3 = A2[:2]

# 3. Draw the supercell parallelogram
ax.plot([P0[0], P1[0], P2[0], P3[0], P0[0]], # x-coordinates
        [P0[1], P1[1], P2[1], P3[1], P0[1]], # y-coordinates
        'r--', linewidth=2, label='Supercell boundary', zorder=2)

# ... (rest of the plotting code remains the same)

# 4. Correct print statement for Supercell dimensions
print(f"Supercell boundary vectors: A1 ({A1[0]:.2f}, {A1[1]:.2f}) and A2 ({A2[0]:.2f}, {A2[1]:.2f})")
ax.set_xlabel('x (Angstrom)', fontsize=14, fontweight='bold')
ax.set_ylabel('y (Angstrom)', fontsize=14, fontweight='bold')
ax.set_title(f'Graphene {nx}x{ny} Superlatice (100 atoms)',
             fontsize=16, fontweight='bold') 
ax.set_aspect('equal')
ax.grid(True, alpha=0.3)
ax.legend(fontsize=12)      
plt.tight_layout()
plt.savefig('graphene_lattice.png', dpi=300, bbox_inches='tight')
print(f"Lattice plot saved as 'graphene_lattice.png'")
with open('graphene_10x10.in', 'w') as f:
    f.write(f"""&control
    calculation = 'scf'
    restart_mode = 'from_scratch'
    pseudo_dir = './pseudo/'
    outdir = './tmp/'
    prefix =  'graphene_10x10'
    verbosity = 'high'  
/

&system
    ibrav = 0
    nat = {nat}
    ntyp = 1
    ecutwfc = 50
    ecutrho= 400
/

&electrons
    conv_thr = 1d-8
    mixing_beta = 0.7
/

ATOMIC_SPECIES
 C  12.0107 C.pbe-n-kjpaw_psl.1.0.0.UPF

CELL_PARAMETERS angstrom
 {A1[0]:.6f} {A1[1]:.6f} {A1[2]:.6f}
 {A2[0]:.6f} {A2[1]:.6f} {A2[2]:.6f}
 {A3[0]:.6f} {A3[1]:.6f} {A3[2]:.6f}
K_POINTS automatic
 2 2 1  0 0 0

ATOMIC_POSITIONS angstrom   
""")
plt.show()         