import numpy as np
import matplotlib.pyplot as plt
from scipy.sparse import diags
from scipy.sparse.linalg import splu

# =============================================================================
# 1. PHYSICAL CONSTANTS (SI) AND EXACT DATA FOR TUNGSTEN CATHODE
# =============================================================================
e_charge = 1.60217663e-19   # Elementary charge (C)
m_e = 9.1093837e-31         # Electron mass (kg)
hbar = 1.0545718e-34        # Reduced Planck constant (J*s)

phi_W_eV = 4.5              # Work function of Tungsten (eV)
E_fermi_eV = 5.78           # Fermi energy of Tungsten (eV)
E_field = 5.0e11            # Maximum electric field at tip (V/m)

# Conversion to Joules and classical turning point
E_kin = E_fermi_eV * e_charge
V_top = (E_fermi_eV + phi_W_eV) * e_charge
x_turn = phi_W_eV / E_field  # 9.0e-12 m (9.0 pm)

# =============================================================================
# 2. SPATIAL GRID (PICOMETERS) AND WAVE PACKET AT FERMI LEVEL
# =============================================================================
Nx = 2400
x = np.linspace(-120e-12, 160e-12, Nx)
dx = x[1] - x[0]

x0 = -45e-12                # Initial position inside the metal (-45 pm)
sigma = 14e-12              # Spatial width of the wave packet (14 pm)
k0 = np.sqrt(2 * m_e * E_kin) / hbar

psi = np.exp(-(x - x0)**2 / (2 * sigma**2)) * np.exp(1j * k0 * x)
psi /= np.sqrt(np.sum(np.abs(psi)**2) * dx)

# Real triangular barrier profile: V(x) = max(0, E_F + phi_W - e*E*x) for x >= 0
V = np.zeros_like(x)
mask_vac = x >= 0
V[mask_vac] = np.maximum(0.0, V_top - e_charge * E_field * x[mask_vac])

# =============================================================================
# 3. CRANK-NICOLSON TIME INTEGRATION (1 ATTOSECOND STEP)
# =============================================================================
dt = 1.0e-18                # 1 attosecond (1e-18 s)
steps = 32                  # Total time = 32 as

alpha = 1j * hbar * dt / (4 * m_e * dx**2)
beta = 1j * dt / (2 * hbar)

diag_A = (1 + 2 * alpha + beta * V)
off_A = -alpha * np.ones(Nx - 1)
A = diags([off_A, diag_A, off_A], [-1, 0, 1], format='csc')

diag_B = (1 - 2 * alpha - beta * V)
off_B = alpha * np.ones(Nx - 1)
B = diags([off_B, diag_B, off_B], [-1, 0, 1], format='csc')

solver = splu(A)

for _ in range(steps):
    psi = solver.solve(B.dot(psi))

prob_trans = np.sum(np.abs(psi[x > x_turn])**2) * dx * 100

# =============================================================================
# 4. HIGH-RESOLUTION VISUALIZATION (100 DPI)
# =============================================================================
x_pm = x * 1e12
x_turn_pm = x_turn * 1e12

plt.rcParams['savefig.dpi'] = 300
fig, ax = plt.subplots(figsize=(9, 5.2), dpi=100)
ax.grid(True, which='both', color='#e0e6ed', linestyle='-', linewidth=0.7)
ax.set_axisbelow(True)

y_max = np.max(np.abs(psi.real)) * 1.28
ax.axvspan(0, x_turn_pm, color='#f4a261', alpha=0.28,
           label=r'Triangular Barrier ($x_t = 9.0\ \mathrm{pm}$)')
ax.axvline(0, color='#3a6ea5', linewidth=1.2, label=r'Cathode Surface ($x = 0$)')
ax.axvline(x_turn_pm, color='#d62728', linestyle='--', linewidth=1.2,
           label=r'Classical Turning Point')

mask_metal = x_pm <= 0
mask_barr = (x_pm >= 0) & (x_pm <= x_turn_pm)
mask_out = x_pm >= x_turn_pm

ax.plot(x_pm[mask_metal], psi.real[mask_metal], color='#00b4d8', linewidth=1.5,
        label=r'Incident / Reflected Wave ($\mathcal{E}_F = 5.78\ \mathrm{eV}$)')
ax.fill_between(x_pm[mask_metal], 0, psi.real[mask_metal], color='#00b4d8', alpha=0.35)

ax.plot(x_pm[mask_barr], psi.real[mask_barr], color='#e76f51', linewidth=1.6,
        label=r'Tunneling Wave Inside Barrier')
ax.fill_between(x_pm[mask_barr], 0, psi.real[mask_barr], color='#e76f51', alpha=0.45)

ax.plot(x_pm[mask_out], psi.real[mask_out], color='#2a9d8f', linewidth=1.5,
        label=r'Emitted Wave into UHV Vacuum')
ax.fill_between(x_pm[mask_out], 0, psi.real[mask_out], color='#2a9d8f', alpha=0.45)

ax.set_xlim(-100, 120)
ax.set_ylim(-y_max, y_max)
ax.set_title(f'Crank-Nicolson Field Emission in Tungsten ($E = 5.0\\times 10^{{11}}\\ \\mathrm{{V/m}}$): $P_{{transmitted}} = {prob_trans:.1f}\\%$',
             fontsize=11.5, weight='bold', pad=12)
ax.set_xlabel('Distance from Cathode Surface $x$ (pm)', fontsize=11)
ax.set_ylabel(r'Real Part of Wavefunction $\mathrm{Re}(\psi)$ ($\mathrm{m}^{-1/2}$)', fontsize=11)

# Info box with calculated data in the bottom right corner
info_box = (
    f"Material: Tungsten (W)\n"
    f"$\\phi_W = {phi_W_eV:.2f}$ eV | $\\mathcal{{E}}_F = {E_fermi_eV:.2f}$ eV\n"
    f"$E_{{peak}} = 5.0 \\times 10^{{11}}$ V/m\n"
    f"$x_{{turning}} = {x_turn_pm:.1f}$ pm\n"
    f"$t_{{sim}} = {steps * dt * 1e18:.0f}$ as ($P_{{trans}} = {prob_trans:.1f}\\%$)"
)
ax.text(0.975, 0.04, info_box, transform=ax.transAxes, fontsize=9,
        verticalalignment='bottom', horizontalalignment='right',
        bbox=dict(boxstyle='round,pad=0.45', facecolor='white', edgecolor='#b0bec5', alpha=0.95))

ax.legend(loc='upper right', frameon=True, facecolor='white', edgecolor='gainsboro', fontsize=9)
plt.tight_layout()
plt.show()
