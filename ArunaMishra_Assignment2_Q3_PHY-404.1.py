import numpy as np
import matplotlib.pyplot as plt

h = 6.626 * 10**(-27)
k = 1.38 * 10**(-16)
Z = 1
T = 10**5
L = 10**(17)
gff = 1
c = 3 * 10**(10)

n = [10**9, 10**12, 10**20]

nu = np.logspace(5, 25, 500)

def B_nu(nu):
    return (2*h*nu**3/c**2)/(np.exp(h*nu/(k*T)) - 1)

def tau_nu(n, nu):
    return 3.7 * 10**8 * T**(-0.5) * Z**2 * n**2 * nu**(-3) * (1 - np.exp(-h*nu/(k*T))) * gff * L

plt.figure(figsize=(10,6))

for i in n:
    tau = tau_nu(i, nu)
    I_nu = B_nu(nu) * (1 - np.exp(-tau))
    plt.loglog(nu, I_nu, label=rf"$n = 10^{{{int(np.log10(float(i)))}}} cm^{-3}$")

plt.xlabel("Frequency")
plt.ylabel("Intensity")
plt.title("Bremsstrahlung Intensity as a function of frequency (Q3)")
plt.legend()
plt.grid(True)
plt.show()


plt.figure(figsize=(10,6))

for i in n:
    tau = tau_nu(i, nu)
    relative_deviation = - np.exp(-tau)
    plt.semilogx(nu, relative_deviation, label=rf"$n = 10^{{{int(np.log10(float(i)))}}} cm^{-3}$")

plt.xlabel("Frequency")
plt.ylabel("Relative Deviation from Blackbody")
plt.title("Relative Deviation from Blackbody as a function of frequency (Q3)")
plt.legend()
plt.grid(True)
plt.show()


