import numpy as np

# Lattice constant
a = 2.46
t = 2.7  # eV, typical graphene hopping parameter
t2 = 0.1 
def f_k_squared(kx, ky, a):
    """Return |f(k)|^2 for graphene."""
    return (
        3
        + 2*np.cos(np.sqrt(3)*ky*a)
        + 4*np.cos(1.5*a*kx)*np.cos(np.sqrt(3)*a*ky/2)
    )

def energies(kx, ky, a, t):
    """Return E+(k), E-(k)."""
    fk2 = f_k_squared(kx, ky, a)
    fk = np.sqrt(fk2)
    return t*fk, -t*fk

def secondneighbors(kx, ky, a):
    """Return g(k)."""
    return (
        2*np.cos(np.sqrt(3)*a*ky)+4*np.cos(3*a*kx/2)*np.cos(np.sqrt(3)*a*ky/2)
    )

def secenergies(kx, ky, a, t2):
    """Return second Neighbors energies"""
    return -t2*secondneighbors(kx, ky, a)
# ---- High-symmetry points ----
kx_G, ky_G = 0, 0
kx_K, ky_K = 2*np.pi/(3*a), 2*np.pi/(3*np.sqrt(3)*a)
kx_M, ky_M = np.pi/a, np.pi/(np.sqrt(3)*a)

# ---- Compute energies ----
E_G_plus, E_G_minus = secenergies(kx_G, ky_G, a, t2)+energies(kx_G, ky_G, a, t)
E_K_plus, E_K_minus = secenergies(kx_K, ky_K, a, t2)+energies(kx_K, ky_K, a, t)
E_M_plus, E_M_minus = secenergies(kx_M, ky_M, a, t2)+energies(kx_M, ky_M, a, t)

print("Gamma point (0,0):")
print("E+ =", E_G_plus, " eV")
print("E- =", E_G_minus, " eV\n")

print("K point (2π/3a, 2π/3√3a):")
print("E+ =", E_K_plus, " eV")
print("E- =", E_K_minus, " eV\n")

print("M point (π/a, π/(√3 a)):")
print("E+ =", E_M_plus, " eV")
print("E- =", E_M_minus, " eV\n")
