# Code Modified by JPGarcia for Python Language 
# Taken from the Text Book by A.A. Mohamad,
# Lattice Boltzmann Method
# Chapter 5
# LBM- 2-D, D2Q9, diffusion equation

import numpy as np
import matplotlib.pyplot as plt

# Definição dos parâmetros
m, n = 51, 51
xl, yl = 1.0, 1.0
dx, dy = xl / (m - 1), yl / (n - 1)
w0 = 4.0 / 9.0
c2 = 1.0 / 3.0
dx = 1.0

# Inicialização das matrizes
f0 = np.zeros((m, n))
f = np.zeros((m, n, 8))
feq = np.zeros((m, n, 8))
f0eq = np.zeros((m, n))
rho = np.zeros((m, n))
x = np.zeros(m)
y = np.zeros(n)
fluxq = np.zeros(m)
flux = np.zeros(m)
Tm = np.zeros(m)
Z = np.zeros((n, m))
w = np.zeros(8)

# Definição das coordenadas
y[0] = 0.0
x[0] = 0.0
for i in range(1, m):
    x[i] = x[i - 1] + dx
for j in range(1, n):
    y[j] = y[j - 1] + dy

# Pesos
w[:4] = 1.0 / 9.0
w[4:] = 1.0 / 36.0

# Parâmetros do modelo
alpha = 0.25
omega = 1.0 / (3.0 * alpha + 0.5)
twall = 1.0
nstep = 400

# Loop de colisão e propagação
for kk in range(nstep):
    # Colisão
    for j in range(n):
        for i in range(m):
            f0eq[i, j] = w0 * rho[i, j]
            f0[i, j] = (1.0 - omega) * f0[i, j] + omega * f0eq[i, j]
            for k in range(8):
                feq[i, j, k] = w[k] * rho[i, j]
                f[i, j, k] = (1.0 - omega) * f[i, j, k] + omega * feq[i, j, k]

    # Streaming
    f[:, :, 0] = np.roll(f[:, :, 0], shift=1, axis=0)
    f[:, :, 1] = np.roll(f[:, :, 1], shift=1, axis=1)
    f[:, :, 2] = np.roll(f[:, :, 2], shift=-1, axis=0)
    f[:, :, 3] = np.roll(f[:, :, 3], shift=-1, axis=1)
    f[:, :, 4] = np.roll(f[:, :, 4], shift=(1, 1), axis=(0, 1))
    f[:, :, 5] = np.roll(f[:, :, 5], shift=(-1, 1), axis=(0, 1))
    f[:, :, 6] = np.roll(f[:, :, 6], shift=(-1, -1), axis=(0, 1))
    f[:, :, 7] = np.roll(f[:, :, 7], shift=(1, -1), axis=(0, 1))

    # Condições de contorno
    # Borda esquerda
    for j in range(n):
        f[0, j, 0] = w[0] * twall + w[2] * twall - f[0, j, 2]
        f[0, j, 4] = w[4] * twall + w[6] * twall - f[0, j, 6]
        f[0, j, 7] = w[7] * twall + w[5] * twall - f[0, j, 5]
    
    # Borda inferior (rebote)
    for i in range(m):
        f[i, 0, 1] = f[i, 1, 1]
        f[i, 0, 4] = f[i, 1, 4]
        f[i, 0, 5] = f[i, 1, 5]
    
    # Borda superior (T=0.0)
    for i in range(m):
        f[i, n-1, 6] = -f[i, n-1, 4]
        f[i, n-1, 3] = -f[i, n-1, 1]
        f[i, n-1, 7] = -f[i, n-1, 5]
    
    # Borda direita
    for j in range(n):
        f[m-1, j, 2] = -f[m-1, j, 0]
        f[m-1, j, 6] = -f[m-1, j, 4]
        f[m-1, j, 5] = -f[m-1, j, 7]
    
    # Atualização da densidade
    for j in range(n):
        for i in range(m):
            rho[i, j] = f0[i, j] + np.sum(f[i, j, :])

# Rotação da matriz para contorno
Z = rho.T
Tm = rho[:, (n - 1) // 2]

# Plotagem
plt.figure(1)
plt.plot(x, Tm)
plt.xlabel('X')
plt.ylabel('T')
plt.title('Perfil de Temperatura')

plt.figure(2)
plt.contour(Z)
plt.xlabel('X')
plt.ylabel('Fluxo')
plt.title('Fluxo')

plt.show()

