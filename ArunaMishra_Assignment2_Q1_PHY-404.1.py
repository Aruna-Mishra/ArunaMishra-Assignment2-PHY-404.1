import numpy as np
import matplotlib.pyplot as plt

h = 6.626 * 10**(-27)
k = 1.38 * 10**(-16)
Z = 1
ne = ni = 10**22
ro = 1
gff = 1

nu_values = np.logspace(6, 16, 60)

r = np.linspace(0.0001, ro, 200)
dr = r[1] - r[0]

def T_1(r):
    return 10**4 * (r/ro)

def T_2(r):
    return 10**6 * np.exp(-r/ro)

def j_nu(T, nu):
    return (6.8 * 10**(-38)/(4*np.pi)) * T**(-0.5) *  Z**2 * ne * ni * np.exp(-h*nu/(k*T)) * gff


def alpha_nu(T, nu):
    return 3.7 * 10**8 * T**(-0.5) *  Z**2 * ne * ni * nu**(-3) * (1 - np.exp(-h*nu/(k*T))) * gff

def I_nu(T_func):
    I_nu_array = np.zeros((len(nu_values), len(r)))
    for i, nu in enumerate(nu_values):
         j_nu_array = np.zeros(len(r))
         alpha_nu_array = np.zeros(len(r))

         for j in range(len(r)):
            T = T_func(r[j])
            j_nu_array[j] = j_nu(T, nu)
            alpha_nu_array[j] = alpha_nu(T, nu)

         for j in range(len(r)):
            intensity = 0.0
            for r_dash in range(j+1):
                tau = np.sum(alpha_nu_array[r_dash:j+1]) * dr
                intensity = intensity + (j_nu_array[r_dash] * np.exp(-tau) * dr)

            I_nu_array[i, j] = intensity

    return I_nu_array

def freq_integrated_I(I_nu_array):
     return np.trapezoid(I_nu_array, nu_values, axis = 0)


I_nu_case1 = I_nu(T_1)
I_nu_case2 = I_nu(T_2)

I_case1 = freq_integrated_I(I_nu_case1)
I_case2 = freq_integrated_I(I_nu_case2)

plt.figure(figsize=(8, 5))
plt.plot(r, I_case1)
plt.xlabel("r")
plt.ylabel("I(r)")
plt.title("Intensity as a function of r (Q1(i))")
plt.grid()
plt.show()
plt.figure(figsize=(8, 5))
plt.plot(r, I_case2)
plt.xlabel("r")
plt.ylabel("I(r)")
plt.title("Intensity as a function of r (Q1(ii))")
plt.grid()
plt.show()


