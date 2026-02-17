#!/usr/bin/env python3
"""Generate Quantum Espresso input file for 10x10 graphene superlattice"""
import numpy as np
a=2.46 #Constant
bond_length=1.42 #Distance between atoms
nx, ny = 10, 5 #100 atoms. There are more cells in x direction
nat = 2*nx*ny #number of atoms
print(f"Creating supercell with {nat} atoms")
a1 = np.array([a/(2*np.sqrt(3))*3, a/(2*np.sqrt(3))*np.sqrt(3),0]) 
a2 = np.array([a/(2*np.sqrt(3))*3, -a/(2*np.sqrt(3))*np.sqrt(3),0]) #Lattice values
a3 = np.array([0,0,25])
A1=a1*nx
A2=a2*ny
A3=a3
basis = [np.array([0,0,0]),
         np.array([bond_length, 0,0])
]
positions= [] 
for i in range(nx):
    for j in range(ny):
       R = i*a1 + j*a2
       for b in basis:
           positions.append(R+b)

#Quantum Espresso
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
    
    for atom in positions:
        f.write(f"C {atom[0]} {atom[1]:.6f} {atom[2]:.6f}\n")

print(f"Generated input file: graphene_10x10.in")
print(f"Total atoms: {nat}")
print(f"Supercell dimensions: {a1[0]:.2f} x {a2[1]:.2f} x {a3[2]:.2f} Angstrom") 
       