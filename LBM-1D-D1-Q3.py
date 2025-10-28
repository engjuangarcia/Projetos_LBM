# Code Modified by JPGarcia for Python Language 
# Taken from the Text Book by A.A. Mohamad,
# Lattice Boltzmann Method
# Chapter 5
# LBM- 1-D, diffusion equation D1Q3 
# with Boundary Conditions

import numpy as np
import matplotlib.pyplot as plt

m = 101
w0=4./6.   
w1=1./6.
c2=1./3.
w2=w1
dx=1.0
rho=np.zeros(m)
f0=np.zeros(m)
f1=np.zeros(m)
f2=np.zeros(m)
x=np.zeros(m)
flux=np.zeros(m)
fluxq=np.zeros(m)
x = np.zeros(m)
x[0] = 0.0  # The Index starts in 0 on Python

# it adds dx to the values of x
for i in range(m - 1):
    x[i + 1] = x[i] + dx

alpha = 0.25
omega = 1 / (3*alpha + 0.5)
twall = 1.0
nstep = 200

# it adds dx to the values of x
for i in range(m - 1):
    x[i + 1] = x[i] + dx

for i in range(m - 1):
    f0[i]=w0*rho[i]
    f1[i]=w1*rho[i]
    f2[i]=w1*rho[i]

#Collision:
for k1 in range (nstep - 1):
    for i in range(m - 1):
        feq0=w0*rho[i]
        feq=w1*rho[i]
        f0[i]=(1-omega)*f0[i]+omega*feq0
        f1[i]=(1-omega)*f1[i]+omega*feq
        f2[i]=(1-omega)*f2[i]+omega*feq

    # Streaming:
    for i in range(m - 1):
        f1[m - i - 1] = f1[m - i - 2]  # It fixes the index
        f2[i] = f2[i + 1]

    # Boundary condition:
    f1[0]=twall-f2[0]-f0[0]
    f1[m-1]=f1[m-2]
    f2[m-1]=f2[m-2]
    f0[m-1]=f0[m-2]
    for j in range(m - 1):
        rho[j]=f1[j]+f2[j]+f0[j]

# Flux:
for k in range (m - 1):
    flux[k]=omega*(f1[k]-f2[k])/c2
for k in range (m - 2):
    fluxq[k]=rho[k]-rho[k+1]
fluxq[m-1]=fluxq[m-2]

# Graph 1 - Temperature
plt.figure(1)
plt.plot(x, rho)
plt.title('Temperature')
plt.xlabel('X')
plt.ylabel('T')

# Graph 2 - Flux
plt.figure(2)
plt.plot(x, flux, 'o')
plt.title('Flux, time step=200')
plt.xlabel('X')
plt.ylabel('Flux')

# Show the graphs
plt.show()