import numpy as np
import matplotlib.pyplot as plt

q = - 4.8 * 10**(-10)
b = 10**(-8)
c = 3 * 10**(10)

v_values = [0.1*c, 0.999*c]
t = np.linspace(-10**(-16), 10**(-16), 1000)

def Ex(t, v):
    gamma = (1/(1 - ((v/c)**2)))**(0.5)
    value = - (q * v * gamma * t)/(((gamma*v*t)**2 + b**2)**(1.5))
    return value

def Ey(t, v):
    gamma = (1/(1 - ((v/c)**2)))**(0.5)
    value = (q * gamma * b)/(((gamma*v*t)**2 + b**2)**(1.5))
    return value

def Bz(t, v):
    E_y = Ey(t, v)
    return (v/c) * E_y

for v in v_values:
    E_x_ = Ex(t, v)
    E_y_ = Ey(t, v)
    B_z_ = Bz(t, v)

    plt.figure()
    plt.plot(t, E_x_)
    plt.xlabel("time")
    plt.ylabel("Ex")
    plt.grid(True)
    plt.title(f"Ex as a function of t (v = {v/c:.3f}c) (Q2 (A))")
    plt.show()
    plt.plot(t, E_y_)
    plt.xlabel("time")
    plt.ylabel("Ey")
    plt.grid(True)
    plt.title(f"Ey as a function of t (v = {v/c:.3f}c) (Q2 (A))")
    plt.show()
    plt.plot(t, B_z_)
    plt.xlabel("time")
    plt.ylabel("Bz")
    plt.grid(True)
    plt.title(f"Bz as a function of t (v = {v/c:.3f}c) (Q2 (A))")
    plt.show()
