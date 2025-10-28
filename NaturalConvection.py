import numpy as np
import matplotlib.pyplot as plt
from matplotlib import cm

# Parâmetros da simulação
Lx, Ly = 100, 200      # Dimensões da grade (altura e largura da placa)
Nx, Ny = 100, 200      # Resolução da grade
nu = 0.1               # Viscosidade cinemática
alpha = 0.01           # Difusividade térmica
beta = 0.003           # Coeficiente de expansão térmica
g = 9.81               # Aceleração da gravidade
Th, Tc = 1.0, 0.0      # Temperaturas da parede e ambiente
Ra = 1e6               # Número de Rayleigh
dt = 0.01              # Passo de tempo
num_steps = 5000       # Número de passos de tempo
tau_f = 0.6            # Tempo de relaxamento para o fluido
tau_t = 0.6            # Tempo de relaxamento para a temperatura

# Funções de distribuição de equilíbrio para densidade e temperatura
def equilibrium_rho(u, v, rho):
    return np.array([
        rho * (1 - 1.5 * (u**2 + v**2)),
        rho * (1 + 3 * u + 4.5 * u**2 - 1.5 * (u**2 + v**2)),
        rho * (1 - 3 * u + 4.5 * u**2 - 1.5 * (u**2 + v**2)),
        rho * (1 + 3 * v + 4.5 * v**2 - 1.5 * (u**2 + v**2)),
        rho * (1 - 3 * v + 4.5 * v**2 - 1.5 * (u**2 + v**2)),
        rho * (1 + 3 * (u + v) + 4.5 * (u + v)**2 - 1.5 * (u**2 + v**2)),
        rho * (1 + 3 * (u - v) + 4.5 * (u - v)**2 - 1.5 * (u**2 + v**2)),
        rho * (1 - 3 * (u + v) + 4.5 * (u + v)**2 - 1.5 * (u**2 + v**2)),
        rho * (1 - 3 * (u - v) + 4.5 * (u - v)**2 - 1.5 * (u**2 + v**2))
    ])

# Inicialização das variáveis
rho = np.ones((Nx, Ny))
u = np.zeros((Nx, Ny))
v = np.zeros((Nx, Ny))
T = np.zeros((Nx, Ny))
T[:, 0] = Th  # Paredes laterais quentes
T[:, -1] = Tc  # Ambiente

# Funções de distribuição
f = equilibrium_rho(u, v, rho)
g = np.copy(T)

# Força de empuxo térmica
def compute_buoyancy(T):
    return beta * g * (T - Tc)

# Função de visualização
def plot_simulation(step):
    plt.figure(figsize=(12, 5))
    
    # Temperatura
    plt.subplot(1, 2, 1)
    plt.imshow(T, cmap=cm.inferno, origin='lower', vmin=Tc, vmax=Th)
    plt.colorbar(label="Temperatura")
    plt.title(f'Distribuição de Temperatura no Passo {step}')
    
    # Campo de velocidades
    plt.subplot(1, 2, 2)
    plt.quiver(u, v, scale=10)
    plt.title(f'Campo de Velocidade no Passo {step}')
    plt.xlabel("X")
    plt.ylabel("Y")
    
    plt.tight_layout()
    plt.show()

# Laço principal da simulação
for step in range(num_steps):
    # Cálculo da força de empuxo térmica
    Fy = compute_buoyancy(T)
    
    # Funções de equilíbrio
    feq = equilibrium_rho(u, v, rho)
    geq = T

    # Colisão para f e g
    f += -(f - feq) / tau_f
    g += -(g - geq) / tau_t

    # Streaming
    f = np.roll(f, 1, axis=1)
    g = np.roll(g, 1, axis=1)

    # Condições de contorno
    T[:, 0] = Th
    T[:, -1] = Tc
    
    # Cálculo das variáveis macroscópicas
    rho = np.sum(f, axis=0)
    u = np.sum(f * np.array([0, 1, -1, 0, 0, 1, -1, -1, 1]).reshape(9, 1, 1), axis=0) / rho
    v = (np.sum(f * np.array([0, 0, 0, 1, -1, 1, 1, -1, -1]).reshape(9, 1, 1), axis=0) / rho) + Fy * dt

    # Visualizar a cada 500 passos
    if step % 500 == 0:
        plot_simulation(step)
