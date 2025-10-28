import numpy as np
import matplotlib.pyplot as plt

# Parameters
m, n = 51, 51
xl, yl = 1.0, 1.0
dx, dy = xl / (m - 1), yl / (n - 1)
dx2, dy2 = dx * dx, dy * dy
dt = 0.0001
alpha = 0.25
Twall = 1.0

# Initialize arrays
T = np.zeros((m, n))
To = np.zeros((m, n))
Tm = np.zeros(m)
z = np.zeros((n, m))
x = np.zeros(m)
y = np.zeros(n)

# Boundary conditions
x[0], y[0] = 0.0, 0.0
for i in range(1, m):
    x[i] = x[i - 1] + dx
for j in range(1, n):
    y[j] = y[j - 1] + dy

# Left vertical boundary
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
    
    # Update
    To[1:m-1, 1:n-1] = T[1:m-1, 1:n-1]
    
    # Bottom boundary, adiabatic
    To[1:m-1, 0] = To[1:m-1, 1]
    
    # Right boundary, T = 0
    To[m-1, :] = 0.0

# Extract mid-line temperature profile
Tm[:] = To[:, (n - 1) // 2]

# Matrix rotation for contour plotting
z = To.T

# Plot results
plt.figure(1)
plt.plot(x, Tm, 'x')
plt.xlabel('X')
plt.ylabel('Temperature')
plt.title('Temperature Profile')

plt.figure(2)
plt.contour(z)
plt.xlabel('X')
plt.ylabel('Y')
plt.title('Flux')
plt.show()
