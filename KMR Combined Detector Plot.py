import numpy as np
import matplotlib.pyplot as plt

G = 6.6743e-8
c = 2.9979e10
Msun = 2e33
Rsun = 7e10

# Fixed stellar parameters
M = Msun
R = Rsun

D = 3e23              # 100 kpc
f_ej = 0.01
eps_GW = 0.1
eps_ej = 0.05
v_ej = 0.02*c

# PBH mass ratio range
q = np.logspace(-6, 4, 300)
M_pbh = q * M

# Nonlinear GW energy (Regime B: partial disruption)
beta = 2.0
n = 2.5
E_GW = eps_GW * beta**n * G*M**2/R

# Compute KMR
h_lin = (2*G/(c**4*D)) * (f_ej*M*v_ej**2)
h_nl  = (4/(c**4*D)) * E_GW * q**2

h_tot = h_lin + h_nl

f = np.logspace(-4, 1, 500)
Delta_h = 3e-22
t_rise = 300

h_f = (Delta_h/(2*np.pi*f))*np.exp(-2*np.pi*f*t_rise)

# Simple analytic approximations for detectors:
LISA_noise   = 1e-20 * (1 + (f/1e-3)**2)
DECIGO_noise = 5e-24 * (1 + (1e-1/f)**2)

plt.figure(figsize=(7,5))
plt.loglog(f, h_f, 'k', lw=2, label="KMR (Δh = 3×10⁻²²)")
plt.loglog(f, LISA_noise, 'r--', lw=1.5, label="LISA noise")
plt.loglog(f, DECIGO_noise, 'b--', lw=1.5, label="DECIGO noise")

plt.xlabel("Frequency [Hz]")
plt.ylabel("Strain")
plt.title("Figure 4. KMR vs Detector Sensitivity")
plt.legend()
plt.grid(True, which='both', ls=':')
plt.tight_layout()
plt.show()
