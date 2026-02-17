import matplotlib.pyplot as plt
import numpy as np

# Constants
hbar_vf = 1.05e-26         # ħ * v_f in J·m
delta = 0.01 * 1.6e-19     # 0.01 eV gap in Joules

# Small k-range around Γ (in 1/m)
k = np.linspace(-2e5, 2e5, 300)

# Convert k from 1/m to 1/Å (Angstrom^-1)
k_angstrom = k * 1e-10

# Energy bands in eV
energy = np.sqrt((hbar_vf * k)**2 + (delta / 2)**2) / 1.6e-19
energy_neg = -energy

# Plot only near Γ
plt.figure(figsize=(2, 5))
plt.plot(k_angstrom, energy, label=r'$E_+(k)$', color='orange')
plt.plot(k_angstrom, energy_neg, label=r'$E_-(k)$', color='blue')

plt.xlabel(r'Wavevector $k$ (Å$^{-1}$)')
plt.ylabel('Energy (eV)')
plt.title('Energy bands calculated with E±(k) = sqrt((ℏV_Fk)^2 + (∆/2)^2)')
plt.ylim(-0.015, 0.015)

# Show only Γ at center of x-axis
plt.xticks([0], [r'$\Gamma$'])
plt.grid(True)
plt.legend()
plt.tight_layout()
plt.show()
