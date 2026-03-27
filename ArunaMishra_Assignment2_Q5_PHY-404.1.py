import numpy as np
import matplotlib.pyplot as plt
from scipy.special import kv
from scipy.integrate import quad


q =  4.8 * 10**(-10)
c = 3 * 10**(10)
m = 9.1 * 10**(-28)
alpha = np.pi/3
B = 10**8
ro = 2.8 * 10**(-13)

v1 = 0.01*c
v2 = 0.999*c

omega = np.logspace(13, 25, 1000)

def F(x):
     result = []
     for i in x:
       integral, error = quad(lambda z: kv(5/3, z), i, np.inf)
       result.append(i*integral)
     return np.array(result)

def Synchrotron_spectrum(w, v):
    gamma_val = 1/np.sqrt(1 - (v/c)**2)
    omega_c = 1.5 * gamma_val**2 * ((q*B)/(m*c)) * np.sin(alpha)
    y = w/omega_c
    return ((np.sqrt(3) * q**3 * B * np.sin(alpha))/(2 * np.pi * m * c**2)) * F(y)


def Cyclotron_spectrum(w, v):
    omega_B = ((q*B)/(m*c))
    tolerance = 0.1 * omega_B
    return np.where(np.abs(w - omega_B) < tolerance, (2/3) * ro**2 * c * (v*np.sin(alpha)/c)**2 * B**2, 0)




sync_spectrum1 = Synchrotron_spectrum(omega, v1)
sync_spectrum2 = Synchrotron_spectrum(omega, v2)

cyclo_spectrum1 = Cyclotron_spectrum(omega, v1)
cyclo_spectrum2 = Cyclotron_spectrum(omega, v2)


plt.figure(figsize=(8,5))
plt.loglog(omega, sync_spectrum1, label = "v = 0.01c, syncrotron")
plt.loglog(omega, cyclo_spectrum1, label = "v = 0.01c, cylcotron")
plt.xlabel(r"$\omega$")
plt.ylabel(r"$P(\omega)$")
plt.title("Synchrotron and Cyclotron spectrum (Q5)")
plt.grid(True)
plt.legend()
plt.show()

plt.figure(figsize=(8,5))
plt.loglog(omega, sync_spectrum2, label = "v = 0.999c, synchrotron")
plt.loglog(omega, cyclo_spectrum2, label = "v = 0.999c, cyclotron")
plt.xlabel(r"$\omega$")
plt.ylabel(r"$P(\omega)$")
plt.title("Synchrotron and Cyclotron spectrum (Q5)")
plt.grid(True)
plt.legend()
plt.show()
