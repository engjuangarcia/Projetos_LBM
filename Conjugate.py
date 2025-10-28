# The Conjugate Channel  
# 
# Created by JPGarcia
#
#
#                              Qdot=0
#                 /////////////////////////////////
# Tin------------>.................................<-----
#                 .                               .     |
#                 .                               .     |
#                 .                               .     | D?
#                 .                               .     |
#                 .                               .     |
#                 .................................<-----
#                 .            Cu/Steel           .     | H?
# umean---------->.................................<-----
#                 ^        ^            ^         ^
#                 |        |            |         |
#                 0        qw           qw        L

# Importing libraries:

import numpy as np
import matplotlib.pyplot as plt

#Simulation time:
t = 0.10#s

#Material properties:
rho_l = 996.279#kg/m3
nu = 8.382e-7#m2/s
mu = nu*rho_l
k = 0.611#W/mK
alpha = 1.467e-7#m2/s
alpha_s = 7.8e-5#m2/s

#Domain dimensions:
H = 0.00050#m
L = 0.00150#m
h = 0.00010

#Boundary conditions:
u_mean = 0.10#Average speed, m/s
Tbot = 10.0#C
q = 1e5#W/m2
dTdx = q/k#K/m

#Initial conditions:
Tini = 25.0#C

#Discretizators:
dx = 5.0e-5#m
dt = 5.0e-5#s

#Time steps and grid size:
n_steps = int(t/dt)
nx = int(L/dx) - 1
ny = int(H/dx) - 1

#Non-dimensionalization parameters:
Cx = dx
Ct = dt
Cm = rho_l*Cx**3#To gives a non-dimensional density equal do 1
CT = 50.0 - Tbot
Tref = Tbot

#Non-dimensionalizing quantities that will be used in the simulation:
nu = nu/(Cx*Cx/Ct)
alpha = alpha/(Cx*Cx/Ct)
alpha_s = alpha_s/(Cx*Cx/Ct)
dx = dx/Cx
dt = dt/Ct
rho_l = rho_l/(Cm/Cx**3)
u_mean = u_mean/(Cx/Ct)
dTdx = dTdx/(CT/Cx)
Tini = (Tini - Tref)/CT
Tbot = (Tbot - Tref)/CT

w = np.array([4.0/9.0,1.0/9.0,1.0/9.0,1.0/9.0,1.0/9.0,1.0/36.0,1.0/36.0,1.0/36.0,1.0/36.0])#weights
c = dx/dt#Lattice speed
cx = c*np.array([0, 1, 0, -1, 0, 1, -1, -1, 1])#Lattice velocity - x
cy = c*np.array([0, 0, 1, 0, -1, 1, 1, -1, -1])#Lattice velocity - y
cs2 = (1.0/3.0)*c*c#Square sound speed
tau = nu/cs2 + 0.50*dt
tau_g = alpha/cs2 + 0.50*dt
tau_s = alpha_s/cs2 + 0.50*dt
print('\u03C4 = ',tau)
print('\u03C4_g = ',tau_g)

T = np.zeros((ny+1,nx+1))#Density array
rho = np.zeros((ny+1,nx+1))#Density array
u = np.zeros((ny+1,nx+1))#x-velocity array
v = np.zeros((ny+1,nx+1))#y-velocity array
x = np.zeros(nx+1)#Spatial array
y = np.zeros(ny+1)#Spatial array
f = np.zeros((ny+1,nx+1,9))#Distribution functions
feq = np.zeros((ny+1,nx+1,9))
fpos = np.zeros((ny+1,nx+1,9))#Post-collision distribution functions
g = np.zeros((ny+1,nx+1,9))#Distribution functions
geq = np.zeros((ny+1,nx+1,9))
gpos = np.zeros((ny+1,nx+1,9))#Post-collision distribution functions
for i in range(nx+1):
    for j in range(ny+1):
        rho[j,i] = rho_l
        T[j,i] = Tini
        x[i] = (i + 0.50)*dx
        y[j] = (j + 0.50)*dx
        for k in range(9):
            u_u = u[j,i]*u[j,i] + v[j,i]*v[j,i]#u*u
            u_c = u[j,i]*cx[k] + v[j,i]*cy[k]#u*c
            feq[j,i,k] = w[k]*rho[j,i]*(1 + u_c/cs2 + u_c*u_c/(2*cs2*cs2) - u_u/(2*cs2))#Equilibrium distribution functions
            f[j,i,k] = feq[j,i,k]#Initializing at equilibrium
            geq[j,i,k] = w[k]*T[j,i]*(1 + u_c/cs2 + u_c*u_c/(2*cs2*cs2) - u_u/(2*cs2))#Equilibrium distribution functions
            g[j,i,k] = geq[j,i,k]#Initializing at equilibrium

for step in range(n_steps):
    #Fluid flow field:

    #Collision:
    for i in range(nx+1):
        for j in range(ny+1):
            for k in range(9):
                if (y[j]>h):
                    u_u = u[j,i]*u[j,i] + v[j,i]*v[j,i]#u*u
                    u_c = u[j,i]*cx[k] + v[j,i]*cy[k]#u*c
                    feq[j,i,k] = w[k]*rho[j,i]*(1 + u_c/cs2 + u_c*u_c/(2*cs2*cs2) - u_u/(2*cs2))
                    fpos[j,i,k] = f[j,i,k] + (dt/tau)*(feq[j,i,k] - f[j,i,k])

    #Streaming:
    for i in range(nx+1):
        for j in range(ny+1):
            for k in range(9):
                inext = i + int(cx[k]*dt)
                jnext = j + int(cy[k]*dt)
                if inext>=0 and inext<=nx and jnext>=0 and jnext<=ny:#Excluding boundary conditions
                    if y[j]>h and y[jnext]>h:
                        f[jnext,inext,k] = fpos[j,i,k]
                    elif y[j]>h and y[jnext]<=h:
                        kcont=[0,3,4,1,2,7,8,5,6]
                        f[j,inext,k] = fpos[j,inext,kcont[k]]

    #Boundary conditions:
    for j in range(ny+1):
        if y[j]>h:
            #Outlet:
            f[j,nx,3] = f[j,nx-1,3]#Extrapolation
            f[j,nx,6] = f[j,nx-1,6]#Extrapolation
            f[j,nx,7] = f[j,nx-1,7]#Extrapolation

            #Inlet(constant velocity):
            f[j,0,1] = fpos[j,0,3] - 2.0*w[3]*rho_l*cx[3]*u_mean/cs2#Bounce-back rule
            f[j,0,5] = fpos[j,0,7] - 2.0*w[7]*rho_l*cx[7]*u_mean/cs2#Bounce-back rule
            f[j,0,8] = fpos[j,0,6] - 2.0*w[6]*rho_l*cx[6]*u_mean/cs2#Bounce-back rule
    for i in range(nx+1):
        #Top wall:
        f[ny,i,4] = fpos[ny,i,2]#Bounce-back rule
        f[ny,i,7] = fpos[ny,i,5]#Bounce-back rule
        f[ny,i,8] = fpos[ny,i,6]#Bounce-back rule

        # #Bottom wall:
        # f[0,i,2] = fpos[0,i,4]#Bounce-back rule
        # f[0,i,5] = fpos[0,i,7]#Bounce-back rule
        # f[0,i,6] = fpos[0,i,8]#Bounce-back rule

    #Macroscopic density and velocity (zeroth and forst moments of f):
    for i in range(nx+1):
        for j in range(ny+1):
            if (y[j]>h):
                rho[j,i] = f[j,i,0] + f[j,i,1] + f[j,i,2] + f[j,i,3] + f[j,i,4] + f[j,i,5] + f[j,i,6] + f[j,i,7] + f[j,i,8]
                u[j,i] = (f[j,i,0]*cx[0] + f[j,i,1]*cx[1] + f[j,i,2]*cx[2] + f[j,i,3]*cx[3] + f[j,i,4]*cx[4] + f[j,i,5]*cx[5] + f[j,i,6]*cx[6] + f[j,i,7]*cx[7] + f[j,i,8]*cx[8])/rho[j,i]
                v[j,i] = (f[j,i,0]*cy[0] + f[j,i,1]*cy[1] + f[j,i,2]*cy[2] + f[j,i,3]*cy[3] + f[j,i,4]*cy[4] + f[j,i,5]*cy[5] + f[j,i,6]*cy[6] + f[j,i,7]*cy[7] + f[j,i,8]*cy[8])/rho[j,i]
    #---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
    #Temperature field:
    #Collision:
    for i in range(nx+1):
        for j in range(ny+1):
            for k in range(9):
                if (y[j]>h):
                    u_u = u[j,i]*u[j,i] + v[j,i]*v[j,i]#u*u
                    u_c = u[j,i]*cx[k] + v[j,i]*cy[k]#u*c
                    geq[j,i,k] = w[k]*T[j,i]*(1 + u_c/cs2 + u_c*u_c/(2*cs2*cs2) - u_u/(2*cs2))
                    gpos[j,i,k] = g[j,i,k] + (dt/tau_g)*(geq[j,i,k] - g[j,i,k])
                else:
                    geq[j,i,k] = w[k]*T[j,i]
                    gpos[j,i,k] = g[j,i,k] + (dt/tau_s)*(geq[j,i,k] - g[j,i,k])

    #Streaming:
    for i in range(nx+1):
        for j in range(ny+1):
            for k in range(9):
                inext = i + int(cx[k]*dt)
                jnext = j + int(cy[k]*dt)
                if inext>=0 and inext<=nx and jnext>=0 and jnext<=ny:#Excluding boundary conditions
                    g[jnext,inext,k] = gpos[j,i,k]

    #Boundary conditions:
    for j in range(ny+1):
        if y[j]>h:
            #Outlet:
            g[j,nx,3] = g[j,nx-1,3]#Extrapolation
            g[j,nx,6] = g[j,nx-1,6]#Extrapolation
            g[j,nx,7] = g[j,nx-1,7]#Extrapolation

            #Inlet(inlet temperature):

            g[j,0,1] = 2.0*w[3]*Tini*(1 + (cx[3]*u_mean)**2/(2*cs2*cs2) - (u_mean**2)/(2*cs2)) - gpos[j,0,3]#Anti-bounce-back rule
            g[j,0,5] = 2.0*w[7]*Tini*(1 + (cx[7]*u_mean)**2/(2*cs2*cs2) - (u_mean**2)/(2*cs2)) - gpos[j,0,7]#Anti-bounce-back rule
            g[j,0,8] = 2.0*w[6]*Tini*(1 + (cx[6]*u_mean)**2/(2*cs2*cs2) - (u_mean**2)/(2*cs2)) - gpos[j,0,6]#Anti-bounce-back rule
        else:
            #Outlet:
            g[j,nx,3] = g[j,nx-1,3]#Extrapolation
            g[j,nx,6] = g[j,nx-1,6]#Extrapolation
            g[j,nx,7] = g[j,nx-1,7]#Extrapolation

            #Inlet(inlet temperature):

            g[j,0,1] = 2.0*w[3]*Tini - gpos[j,0,3]#Anti-bounce-back rule
            g[j,0,5] = 2.0*w[7]*Tini - gpos[j,0,7]#Anti-bounce-back rule
            g[j,0,8] = 2.0*w[6]*Tini - gpos[j,0,6]#Anti-bounce-back rule

    for i in range(nx+1):
        # Top wall (Adiabatic):
        g[ny,i,4] = gpos[ny,i,2]  
        g[ny,i,7] = gpos[ny,i,5]  
        g[ny,i,8] = gpos[ny,i,6]  

        # Bottom wall (Heat Flux):
        g[0,i,2] = gpos[0,i,4] + (2*w[4]/cs2)*((dt/dx)*dTdx*alpha) # Bounce-back rule
        g[0,i,5] = gpos[0,i,7] + (2*w[7]/cs2)*((dt/dx)*dTdx*alpha) # Bounce-back rule
        g[0,i,6] = gpos[0,i,8] + (2*w[8]/cs2)*((dt/dx)*dTdx*alpha) # Bounce-back rule


    #Macroscopic temperature (zeroth moment of g):
    for i in range(nx+1):
        for j in range(ny+1):
            T[j,i] = g[j,i,0] + g[j,i,1] + g[j,i,2] + g[j,i,3] + g[j,i,4] + g[j,i,5] + g[j,i,6] + g[j,i,7] + g[j,i,8]

#Results:
x = x*Cx
y = y*Cx
rho = rho*Cm/Cx**3
u = u*Cx/Ct
v = v*Cx/Ct
T = T*CT + Tref

#Other variables:
nu = nu*(Cx*Cx/Ct)
dx = dx*Cx
dt = dt*Ct
rho_l = rho_l*(Cm/Cx**3)
u_mean = u_mean*(Cx/Ct)

#Velocity modulus:
vel = np.sqrt(u*u + v*v)

fig1,ax1=plt.subplots(1,1)
X, Y = np.meshgrid(x, y)
strm = ax1.streamplot(X, Y, u, v, color=vel, linewidth=1, cmap='jet',density=1.5)
cb2 = fig1.colorbar(strm.lines)
cb2.set_label('Vel (m/s)')
ax1.set_title('Linhas de Corrente')
ax1.set_xlabel('x (m)')
ax1.set_ylabel('y (m)')
ax1.set_xlim(0,L)
ax1.set_ylim(0,H)
ax1.set_aspect('equal')

fig2,ax2 = plt.subplots()
cp2 = ax2.contourf(x, y, T,cmap='hot',levels=50)
cb2 = fig2.colorbar(cp2)
#cp1 =plt.contour(x, y, vel, colors='black', linestyles='-')
#plt.clabel(cp1, inline=True,fontsize=14)
ax2.set_xlabel('x(m)')
ax2.set_ylabel('y(m)')
ax2.set_title('Temperatura(C)')
ax2.set_aspect('equal')

plt.show()