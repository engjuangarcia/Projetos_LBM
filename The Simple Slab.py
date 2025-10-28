# The Simple Slab 
# 
# Created by JPGarcia
#
# Analytical Solution to the Problem:
# Step 1. T = T (x) for steady x-direction heat flow
# Step 2. d2T/dx2 = 0, the steady 1-D heat equation with q = 0
# Step 3. T = C1x + C2 is the general solution of that equation
# Step 4. T (x = 0) = T1 and T (x = L) = T2 are the b.c.s
# Step 5. T1 = 0+C2, so C2 = T1; and T2 = C1*L+C2, so C1 = − (T1 − T2)/L
# Step 6. T = T1 − ((T1 − T2)*x)/L; or (T1 − T)/(T1 − T2) = x/L

# Ideia para o programa, criar um programa que resolva 1D com os pesos do programa D1Q3
# Comparar a solução do metódo com o metódo analitico descrito acima e comparar com 
# o fluxo térmico também

# Importing libraries:

import numpy as np
import matplotlib.pyplot as plt

# Variable Declaration:

Nx = 100    # Number of Nodes in the Grid
L = 0.10     # Length of the Slab
w0=4./6.    # Lattice-Boltzmann Weights for D1Q3
w1=1./6.
c2=1./3.
w2=w1
dx=(L/Nx)   
dt = 0.0010

# Solid Properties - What will it be? Cooper? Aluminium? 

rho_s1 = 8934.0;                  # [kg/m3] Copper Density
K_s1 = 401.2;                     # [W/mK] Copper Thermal Condutivity       
cp_s1 = 384.5;                    # [J/kgK] Copper Specific Heat
alpha_s1 = K_s1/(rho_s1*cp_s1);   # [ms/2] Copper Thermal Difusivity    
alpha_s1_non_dim = alpha_s1*dt/dx**2

T_lbm=np.zeros(Nx)
T=np.zeros(Nx)
f0=np.zeros(Nx)
f1=np.zeros(Nx)
f2=np.zeros(Nx)
x=np.zeros(Nx)
flux=np.ones(Nx)
flux_lbm=np.zeros(Nx)
fluxq=np.zeros(Nx)
x = np.zeros(Nx)
x[0] = 0.0 # it defines the origin of the x vector

tau = alpha_s1_non_dim/c2 + 0.5
print(tau)
omega = 1 / tau
twall_left = 1.0
twall_right = 0.0
nstep = 50000

# it adds dx to the values of x - creating the x vector
for i in range(Nx - 1):
    x[i + 1] = x[i] + dx

#print(x,dx) # Test to see if the x vector 
              # aka the dimension vector is working
#print(T_lbm,f0,f1,f2,flux,flux_lbm,fluxq) # This prints all the vectors,
                                  # it is great to check them
#print(omega, 1/omega) # prints the Omega and the relaxation time

# Initialisation - (the distribution functions
#  are initialized at equilibrium condition):
for i in range(Nx - 1):
    f0[i]=w0*T_lbm[i]
    f1[i]=w1*T_lbm[i]
    f2[i]=w1*T_lbm[i]
#f0,f1 and f2 are the distribution functions. 
#the w0*T_lbm[i], w1*T_lbm[i] and w1*T_lbm[i] are the feq functions.

# T_old = T_lbm
# Er = 1e-12
# erro = 10
# t_step = 0
for k1 in range (nstep - 1):
#while erro>Er:
# Collision:
    for i in range(Nx - 1):
        feq0=w0*T_lbm[i]
        feq=w1*T_lbm[i]
        f0[i]=f0[i]+omega*(feq0-f0[i])
        f1[i]=f1[i]+omega*(feq-f1[i])
        f2[i]=f2[i]+omega*(feq-f2[i])
# In this for the Equilibrium Functions are created
# The post-equilibrium functions are added to their own values

# Streaming:
    for i in range(Nx - 1):
        f1[Nx - i - 1] = f1[Nx - i - 2]  # It fixes the index
        f2[i] = f2[i + 1]

# Boundary condition:
    f1[0]=twall_left-f2[0]-f0[0]
    f2[Nx-1]=twall_right-f1[Nx-1]-f0[Nx-1]
    
# Macroscopic Variables  
    for j in range(Nx - 1):
        T_lbm[j]=f1[j]+f2[j]+f0[j]

# Regime error:
#     if t_step%100==0:
#         erro = np.max(np.abs(T_lbm - T_old))
#         T_old = T_lbm
#     t_step += 1
# print(erro*1e15)

# Flux:
for k in range (Nx - 1):
    flux_lbm[k]=omega*(f1[k]-f2[k])/c2
for k in range (Nx - 2):
    fluxq[k] = K_s1*(T_lbm[k]-T_lbm[k+1])/dx
fluxq[Nx-1]=fluxq[Nx-2]

# Analytical Analysis
# The Analytical Solution to the 1D Conduction for the Temperature:
T = twall_left - ((twall_left - twall_right)*x)/L

# The Analytical Solution to the 1D Conduction for the Flux:
flux = flux*K_s1*((twall_left - twall_right)/L)

# Graph 1 - Temperature
#print(T,x) # Print the Arrays in the terminal
plt.figure(1)
plt.plot(x,T,label='Solução Analítica',color='b')
plt.plot(x, T_lbm,'bo',markersize=2, label='Solução LBM', color='r')
plt.title('Distribuição de Temperatura para Uma Placa Plana')
plt.xlabel('X[m]')
plt.ylabel('T[ºC]')
plt.grid(True, 'major', color='#2f8ca3')
plt.legend()

# Graph 2 - Flux
plt.figure(2)
plt.plot(x, flux,label='Solução Analítica: '+str(flux[1])+' W/m²',color='b')
#plt.plot(x, flux_lbm,'bo',markersize=2)
plt.plot(x, fluxq,'bo', label='Solução LBM',markersize=2,color='r')
plt.title('Distribuição do Fluxo de Calor para Uma Placa Plana')
plt.xlabel('X[m]')
plt.ylabel('Fluxo de Calor [W/m²]')
plt.grid(True, 'major', color='#2f8ca3')
plt.legend()

# Show the Graphs
plt.show()
