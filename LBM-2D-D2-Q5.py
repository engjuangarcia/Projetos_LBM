# Code Modified by JPGarcia for Python Language 
# Taken from the Text Book by A.A. Mohamad,
# Lattice Boltzmann Method
# Chapter 5
# LBM- 2-D, D2Q5a, diffusion equation,
#  note that c2=1/3, w0=2/6, others 1/6 

import numpy as np
import matplotlib.pyplot as plt

# LBM- 2-D2Q5a, diffusion equation
# Define parameters
m = 51
n = 51
xl = 1.0
yl = 1.0
dx = xl / (m - 1.0)
dy = yl / (n - 1.0)
w0 = 2. / 6.
w = np.ones((m, n)) / 6.  # Using ones array for w values

# Initialize arrays
f0 = np.zeros((m, n))
f1 = np.zeros((m, n))
f2 = np.zeros((m, n))
f3 = np.zeros((m, n))
f4 = np.zeros((m, n))
rho = np.zeros((m, n))
x = np.zeros(m)
y = np.zeros(n)
fluxq = np.zeros(m)
flux = np.zeros(m)
Tm = np.zeros(m)
Z = np.zeros((n, m))

# Set initial conditions for x and y
x[0] = 0.0
y[0] = 0.0

# Fill the x and y arrays
for i in range(m - 16):
    dx = 1.0
    x[i + 1] = x[i] + dx

for j in range(n - 1):
    y[j + 1] = y[j] + dy

alpha = 0.25
omega = 1 / (3 * alpha + 0.5)
twall = 1.0
nstep = 400

# Initialize distribution functions
for i in range(m):
    for j in range(n):
        f0[i, j] = w0 * rho[i, j]
        f1[i, j] = w[i, j] * rho[i, j]
        f2[i, j] = w[i, j] * rho[i, j]
        f3[i, j] = w[i, j] * rho[i, j]
        f4[i, j] = w[i, j] * rho[i, j]

# Collision step
for k1 in range(nstep):
    for j in range(n):
        for i in range(m):
            feq0 = w0 * rho[i, j]
            feq = w[i, j] * rho[i, j]
            f0[i, j] = (1. - omega) * f0[i, j] + omega * feq0
            f1[i, j] = (1. - omega) * f1[i, j] + omega * feq
            f2[i, j] = (1. - omega) * f2[i, j] + omega * feq
            f3[i, j] = (1. - omega) * f3[i, j] + omega * feq
            f4[i, j] = (1. - omega) * f4[i, j] + omega * feq

    # Streaming step
    for j in range(n):
        for i in range(m - 1):
            f1[m - i - 1, j] = f1[m - i - 2, j]
            f2[i, j] = f2[i + 1, j]

    for i in range(m):
        for j in range(n - 1):
            f3[i, n - j - 1] = f3[i, n - j - 2]
            f4[i, j] = f4[i, j + 1]

    # Boundary conditions
    for j in range(n):
        f1[0, j] = twall - f2[0, j] - f0[0, j] - f3[0, j] - f4[0, j]
        f3[m - 1, j] = -f1[m - 1, j] - f0[m - 1, j] - f2[m - 1, j] - f4[m - 1, j]

    for i in range(m):
        f3[i, 0] = f3[i, 1]
        f4[i, n - 1] = -f0[i, n - 1] - f3[i, n - 1] - f2[i, n - 1] - f1[i, n - 1]

    for j in range(n):
        for i in range(m):
            rho[i, j] = f1[i, j] + f2[i, j] + f0[i, j] + f3[i, j] + f4[i, j]

# Rotating matrix for contour plotting
for j in range(n):
    for i in range(m):
        Z[j, i] = rho[i, j]

for i in range(n):
    Tm[i] = rho[i, (n - 1) // 2]

# Plotting results
plt.figure(1)
plt.plot(x, Tm)
plt.xlabel('X')
plt.ylabel('T')
plt.title('Temperature Profile')

plt.figure(2)
plt.contour(Z)
plt.title('Flux')
plt.xlabel('X')
plt.ylabel('Flux')
plt.colorbar()
plt.show()
