import numpy as np
import matplotlib.pyplot as plt
from scipy.special import kv

Z = 1
e = - 4.8 * 10**(-10)
b = 2
c = 3 * 10**(10)
m = 9.1 * 10**(-28)

v1 = 0.1*c
v2 = 0.999*c

omega = np.logspace(5, 20, 1000)

def spectrum(w, v):
     gamma = 1/np.sqrt(1 - (v/c)**2)
     x = (b*w)/(gamma**2 * c)
     return ((8 * Z**2 * e**6)/(3 * np.pi * b**2 * c**5 * m**2)) * x**2 * kv(1, x)



spectrum1 = spectrum(omega, v1)
spectrum2 = spectrum(omega, v2)

plt.figure(figsize=(8,5))
plt.loglog(omega, spectrum1, label = "v = 0.1c")
plt.loglog(omega, spectrum2, label = "v = 0.999c")
plt.xlabel(r"$\omega$")
plt.ylabel(r"$dW/d\omega$")
plt.title("Bremsstrahlung emission spectrum (Q2 B)")
plt.grid(True)
plt.legend()
plt.show()


