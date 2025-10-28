# Simple Channel Heat Transfer
#
# Created by JPGarcia
#
#
#                              Qdot=0
#                 /////////////////////////////////
#      ---------->.................................<-----
#                 .                               .     |
#      ---------->.                               .     |
#                 .                               .     | D
#      ---------->.                               .     |
#                 .                               .     |
#      ---------->.                               .     |
#                 .                               .     |
# u0   ---------->.................................<-----
#                 /////////////////////////////////
#                 

import numpy as np
import matplotlib.pyplot as plt

# Propriedades do fluido
rho_l = 996.279   # kg/m³
nu = 8.382e-7     # m²/s
mu = nu * rho_l

# Tempo de simulação
t = 0.10  # s

# Dimensões do domínio
D = 0.00050  # m
L = 0.00150  # m

# Condições do problema
u0 = 0.10      # Velocidade média, m/s
Umid = 3 * u0 / 2  # Velocidade máxima

# Discretização
dx = 2.0e-5  # m
dt = 2.0e-5  # s

# Passos de tempo e tamanho da grade
n_steps = int(t / dt)
nx = int(L / dx) - 1
ny = int(D / dx) - 1

# Parâmetros não dimensionais
Cx = dx
Ct = dt
Cm = rho_l * Cx**3  # Para dar uma densidade não dimensional igual a 1

# Não dimensionalizando as quantidades
nu = nu / (Cx * Cx / Ct)
dx = dx / Cx
dt = dt / Ct
rho_l = rho_l / (Cm / Cx**3)
u0 = u0 / (Cx / Ct)

# Parâmetros do LBM
w = np.array([4.0 / 9.0, 1.0 / 9.0, 1.0 / 9.0, 1.0 / 9.0, 1.0 / 9.0, 1.0 / 36.0, 1.0 / 36.0, 1.0 / 36.0, 1.0 / 36.0])
c = dx / dt  # Velocidade do lattice
cx = c * np.array([0, 1, 0, -1, 0, 1, -1, -1, 1])
cy = c * np.array([0, 0, 1, 0, -1, 1, 1, -1, -1])
cs2 = (1.0 / 3.0) * c * c  # Velocidade do som ao quadrado
tau = nu / cs2 + 0.50 * dt

# Inicialização das variáveis
rho = np.ones((ny + 1, nx + 1)) * rho_l
u = np.zeros((ny + 1, nx + 1))
v = np.zeros((ny + 1, nx + 1))
x = np.linspace(0, L, nx + 1)
y = np.linspace(0, D, ny + 1)
f = np.zeros((ny + 1, nx + 1, 9))
feq = np.zeros((ny + 1, nx + 1, 9))
fpos = np.zeros((ny + 1, nx + 1, 9))

# Condições iniciais
for i in range(nx + 1):
    for j in range(ny + 1):
        for k in range(9):
            u_u = u[j, i] ** 2 + v[j, i] ** 2
            u_c = u[j, i] * cx[k] + v[j, i] * cy[k]
            feq[j, i, k] = w[k] * rho[j, i] * (1 + u_c / cs2 + u_c**2 / (2 * cs2**2) - u_u / (2 * cs2))
            f[j, i, k] = feq[j, i, k]

# Loop temporal
for step in range(n_steps):
    # Colisão
    for i in range(nx + 1):
        for j in range(ny + 1):
            for k in range(9):
                u_u = u[j, i] ** 2 + v[j, i] ** 2
                u_c = u[j, i] * cx[k] + v[j, i] * cy[k]
                feq[j, i, k] = w[k] * rho[j, i] * (1 + u_c / cs2 + u_c**2 / (2 * cs2**2) - u_u / (2 * cs2))
                fpos[j, i, k] = f[j, i, k] + (dt / tau) * (feq[j, i, k] - f[j, i, k])
    
    # Advecção (Streaming)
    for i in range(nx + 1):
        for j in range(ny + 1):
            for k in range(9):
                inext = i + int(cx[k] * dt)
                jnext = j + int(cy[k] * dt)
                if inext > nx:
                    inext = 0
                elif inext < 0:
                    inext = nx
                if 0 <= jnext <= ny:
                    f[jnext, inext, k] = fpos[j, i, k]
    
    # Condições de contorno (bounce-back)
    for i in range(nx + 1):
        f[ny, i, 4] = fpos[ny, i, 2]
        f[ny, i, 7] = fpos[ny, i, 5]
        f[ny, i, 8] = fpos[ny, i, 6]
        f[0, i, 2] = fpos[0, i, 4]
        f[0, i, 5] = fpos[0, i, 7]
        f[0, i, 6] = fpos[0, i, 8]
    
    # Atualização das quantidades macroscópicas
    for i in range(nx + 1):
        for j in range(ny + 1):
            rho[j, i] = np.sum(f[j, i, :])
            u[j, i] = np.sum(f[j, i, :] * cx) / rho[j, i]
            v[j, i] = np.sum(f[j, i, :] * cy) / rho[j, i]

# Re-dimensionalizando os resultados
x *= Cx
y *= Cx
u *= Cx * Cx / Ct
rho *= Cm / Cx**3
u *= Cx / Ct
v *= Cx / Ct

# Cálculo do módulo da velocidade
vel = np.sqrt(u**2 + v**2)

# Plot das linhas de corrente
fig, ax = plt.subplots()
X, Y = np.meshgrid(x, y)
strm = ax.streamplot(X, Y, u, v, color=vel, linewidth=1, cmap='jet', density=1.5)
cbar = fig.colorbar(strm.lines)
cbar.set_label('Velocidade (m/s)')
ax.set_title('Linhas de Corrente')
ax.set_xlabel('x (m)')
ax.set_ylabel('y (m)')
ax.set_xlim(0, L)
ax.set_ylim(0, D)
ax.set_aspect('equal')
plt.show()
