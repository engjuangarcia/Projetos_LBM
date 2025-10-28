import numpy as np
import matplotlib.pyplot as plt

# Parâmetros
m, n = 51, 51
xl, yl = 1.0, 1.0
dx, dy = xl / (m - 1), yl / (n - 1)
dx2, dy2 = dx * dx, dy * dy
dt = 0.0001
alpha = 0.25
Twall = 1.0

# Inicialização das matrizes
T = np.zeros((m, n))
To = np.zeros((m, n))
Tm = np.zeros(m)
z = np.zeros((n, m))
x = np.linspace(0, xl, m)
y = np.linspace(0, yl, n)

# Condições de contorno
T[0, :] = Twall
To[0, :] = Twall

nstep = 1600
for kk in range(nstep):
    for j in range(1, n - 1):
        for i in range(1, m - 1):
            xterm = (To[i + 1, j] + To[i - 1, j]) / dx2
            yterm = (To[i, j + 1] + To[i, j - 1]) / dy2
            dd = 1.0 / dx2 + 1.0 / dy2
            T[i, j] = To[i, j] + dt * alpha * (xterm + yterm - 2.0 * To[i, j] * dd)
    
    # Atualização das temperaturas
    To[1:m-1, 1:n-1] = T[1:m-1, 1:n-1]
    
    # Condição de contorno inferior (adiabática)
    To[1:m-1, 0] = To[1:m-1, 1]
    
    # Condição de contorno direita (T = 0)
    To[m-1, :] = 0.0

# Extração do perfil de temperatura na linha do meio
Tm[:] = To[:, (n - 1) // 2]

# Rotação da matriz para o gráfico de contorno
z = To.T

# Plot dos resultados
plt.figure(1)
plt.plot(x, Tm, 'x')
plt.xlabel('X')
plt.ylabel('Temperatura')
plt.title('Perfil de Temperatura')

plt.figure(2)
plt.contour(z)
plt.xlabel('X')
plt.ylabel('Y')
plt.title('Fluxo de Calor')
plt.show()
