import numpy as np

# --- Define Kekulé-Y Graphene Geometry and Hopping Parameters ---

# Lattice constant of pristine graphene
a_pristine = 2.46  # Angstroms
# Pristine carbon-carbon bond length (approx)
d_pristine = a_pristine / np.sqrt(3)

# Define pristine lattice vectors
a1 = np.array([np.sqrt(3)/2, 1/2]) * a_pristine
a2 = np.array([np.sqrt(3)/2, -1/2]) * a_pristine

# Define the new, larger lattice vectors for the Kekulé-Y distorted cell
A1_kekule = 2 * a1 + a2
A2_kekule = a1 + 2 * a2

# Define bond lengths in the Kekulé-Y distorted lattice
bond_strength_ratio = 0.05  # Example: 5% distortion
d_short = d_pristine * (1 - bond_strength_ratio)
d_long = d_pristine * (1 + bond_strength_ratio)

# Define the 12 basis atom positions within the Kekulé-Y unit cell (relative to origin at (0,0))
basis_atoms_kekule_y = [
    np.array([0, 0]),                                   # Atom 1 (origin)
    np.array([d_short, 0]),                            # Atom 2 (short bond along x)
    np.array([d_long * np.cos(np.pi/3), d_long * np.sin(np.pi/3)]), # Atom 3 (long bond)
    np.array([d_long * np.cos(np.pi/3) + d_short * np.cos(-np.pi/3), d_long * np.sin(np.pi/3) + d_short * np.sin(-np.pi/3)]), # Atom 4
    np.array([A1_kekule[0] - d_long * np.cos(np.pi/3), A1_kekule[1] - d_long * np.sin(np.pi/3)]), # Atom 5
    np.array([A1_kekule[0] - d_short, A1_kekule[1]]),     # Atom 6
    np.array([A1_kekule[0], A1_kekule[1]]),            # Atom 7
    np.array([A2_kekule[0] - d_long * np.cos(np.pi/3), A2_kekule[1] + d_long * np.sin(np.pi/3)]), # Atom 8
    np.array([A2_kekule[0] - d_short, A2_kekule[1]]),     # Atom 9
    np.array([A2_kekule[0], A2_kekule[1]]),            # Atom 10
    np.array([A1_kekule[0] + A2_kekule[0] - d_long * np.cos(np.pi/3), A1_kekule[1] + A2_kekule[1] + d_long * np.sin(np.pi/3)]), # Atom 11
    np.array([A1_kekule[0] + A2_kekule[0] - d_short, A1_kekule[1] + A2_kekule[1]]) # Atom 12
]

# Define hopping parameters
t0 = 2.7  # Pristine hopping energy in eV
delta_t = 0.3 * t0 # Modulation strength
t_short = t0 + delta_t # Hopping for short bonds
t_long = t0 - delta_t # Hopping for long bonds

# Define tolerance for distance checks
tolerance = 0.05

# --- Define Build Hamiltonian Function ---

def build_kekule_hamiltonian(k_vector, basis_atoms, A1, A2, t_short, t_long):
    """
    Builds the k-dependent Hamiltonian matrix for Kekulé-Y graphene
    using the tight-binding model.

    Args:
        k_vector (np.array): The k-vector in reciprocal space [kx, ky].
        basis_atoms (list): List of numpy arrays for basis atom positions.
        A1 (np.array): First Kekulé lattice vector.
        A2 (np.array): Second Kekulé lattice vector.
        t_short (float): Hopping energy for short bonds.
        t_long (float): Hopping energy for long bonds.

    Returns:
        np.array: The complex Hamiltonian matrix H(k).
    """
    num_atoms = len(basis_atoms)
    H_k = np.zeros((num_atoms, num_atoms), dtype=complex)
    tolerance = 0.05 # Use the tolerance defined outside the function

    for i in range(num_atoms):
        for l1 in [-1, 0, 1]: # Sum over lattice vectors R_l = l1*A1 + l2*A2
            for l2 in [-1, 0, 1]:
                R_l = l1 * A1 + l2 * A2
                for j in range(num_atoms):
                    # Vector from atom i in home cell to atom j in cell R_l
                    vector_i_to_j_Rl = basis_atoms[j] + R_l - basis_atoms[i]
                    distance = np.linalg.norm(vector_i_to_j_Rl)

                    hopping_term = 0.0
                    # Assign hopping based on distance (considering nearest neighbors)
                    if np.isclose(distance, d_short, atol=tolerance):
                        hopping_term = t_short
                    elif np.isclose(distance, d_long, atol=tolerance):
                        hopping_term = t_long
                    # Add hopping term to the Hamiltonian matrix element H_k[i, j]
                    # with the phase factor e^(i k . R_l)
                    if hopping_term != 0.0:
                         H_k[i, j] += hopping_term * np.exp(1j * np.dot(k_vector, R_l))
    return H_k

# --- Calculate Effective Mass using Analytical Formula (Agapito's model) ---

# Physical constants
hbar_J = 1.0545718e-34  # Reduced Planck constant in J*s
m_e_kg = 9.10938356e-31 # Electron mass in kg

# Use the reported band gap value (Delta)
Delta_eV_reported = 0.05 # Band gap in eV (50 meV)

# Convert reported band gap to Joules for consistency with SI units
Delta_J_reported = Delta_eV_reported * 1.60218e-19 # Band gap in Joules

# Use pristine hopping energy (t0) and lattice constant (a_pristine) for 't' and 'a' in the formula
# Convert to appropriate units for formula (Joules and meters)
t_J = t0 * 1.60218e-19   # Pristine hopping energy in Joules
a_m = a_pristine * 1e-10  # Lattice constant in meters

print("Calculating Effective Mass using analytical formula:")
print(f"  Reported band gap Delta = {Delta_eV_reported} eV")
print(f"  Pristine hopping t0 = {t0} eV")
print(f"  Pristine lattice constant a_pristine = {a_pristine} Angstroms")

# Use the plausible unit-consistent analytical formula: m* = (2 * hbar^2 * Delta) / (3 * (t*a)^2)
# This formula is derived from gapped Dirac cone effective mass and is dimensionally consistent for mass in kg
# when hbar is in J.s, Delta is in J, t is in J, and a is in m.
# NOTE: The formula provided earlier by the user was m*=\frac{2\hbar \Delta}{3t^2a^2}, which
# had unit inconsistencies with standard parameter definitions. This code uses the
# unit-consistent interpretation m* = (2 * hbar^2 * Delta) / (3 * (t*a)^2).

m_star_agapito_formula_kg = (2 * hbar_J**2 * Delta_J_reported) / (3 * (t_J * a_m)**2)

# Convert effective mass to units of electron mass (m_e)
m_star_agapito_formula_me = m_star_agapito_formula_kg / m_e_kg


print(f"\nCalculated Effective Mass:")
print(f"  Result: {m_star_agapito_formula_kg:.4e} kg (~{m_star_agapito_formula_me:.4e} m_e)")

# Based on the calculation, the effective mass is approximately 0.0057575 times the electron mass.
# This value is likely the "good result" the user obtained and was referring to as the "last effective mass".