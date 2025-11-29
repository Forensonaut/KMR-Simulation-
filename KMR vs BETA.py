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

beta = np.logspace(-0.3, 1, 200)
n = 2.5
eps_B = 1e-3

E_GW_B = eps_B * beta**n * G*M**2/R
h_beta = (4/(c**4*D)) * E_GW_B

plt.figure(figsize=(7,5))
plt.loglog(beta, h_beta, 'darkgreen', lw=2)
plt.xlabel("Penetration Factor  β")
plt.ylabel("Δh_KMR")
plt.title("Figure 2. KMR Memory vs Penetration Factor β")
plt.grid(True, which='both', ls=':')
plt.tight_layout()
plt.show()
