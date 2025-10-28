import numpy as np
import matplotlib.pyplot as plt

# Parâmetros da simulação
Nx = 100                # Número de nós (discretização da placa)
Lx = 1.0                # Comprimento da placa (em metros)
dx = Lx / Nx            # Espaçamento entre os nós
alpha = 0.01            # Difusividade térmica do material
dt = 0.01              # Passo de tempo
num_steps = 1100        # Número de passos de tempo

# Cálculo do parâmetro tau
tau = alpha / (dx**2 / dt) + 0.5

# Condições de contorno de temperatura
T_left = 1.0            # Temperatura na extremidade esquerda (aquecida)
T_right = 0.0           # Temperatura na extremidade direita (ambiente)

# Função de equilíbrio para distribuição de temperatura
def equilibrium(T):
    return T * np.ones((3, Nx))

# Inicialização da temperatura e das distribuições
T = np.zeros(Nx)
T[0] = T_left
T[-1] = T_right
f = equilibrium(T)

# Laço principal da simulação
for step in range(num_steps):
    # Função de distribuição de equilíbrio
    feq = equilibrium(T)

    # Colisão
    f = (1 - 1 / tau) * f + (1 / tau) * feq

    # Streaming (fluxo da distribuição para as células vizinhas)
    f[1, 1:] = f[1, :-1]     # Direção para a direita
    f[2, :-1] = f[2, 1:]     # Direção para a esquerda

    # Aplicação das condições de contorno
    f[1, 0] = T_left
    f[2, -1] = T_right

    # Cálculo da temperatura (variável macroscópica)
    T = np.sum(f, axis=0)
    
    # Visualização periódica
    if step % 100 == 0:
        plt.plot(T, label=f"Passo {step}")
        plt.xlabel("Posição")
        plt.ylabel("Temperatura")
        plt.title("Distribuição de Temperatura ao Longo da Placa")
        plt.legend()
        plt.pause(0.1)

plt.show()
