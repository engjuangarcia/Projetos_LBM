# The Poiseuille Flow 
# 
# Created by JPGarcia
#

# Importing libraries:

import numpy as np
import matplotlib.pyplot as plt

# Variable Declaration:

#Material properties:
rho_l = 996.279#kg/m3
nu = 8.382e-7#m2/s
mu = nu*rho_l

#Domain dimensions:
D = 0.00050#m

#Problem conditions:
u_mean = 0.20#Average speed, m/s
Umid = 3*u_mean/2#Maximum speed
dPdx = 8.0*Umid*mu/(D**2)#Pressure difference, N/m3

#Discretizators:
dx = 2.0e-5#m
dt = 2.0e-5#s

#Grid size:
nx_lw = 9
nx_wn = 10
ny_lw = int(D/dx) - 1
ny_wn = int(D/dx)

#Non-dimensionalization parameters:
Cx = dx
Ct = dt
Cm = rho_l*Cx**3#To gives a non-dimensional density equal do 1

#Non-dimensionalizing quantities that will be used in the simulation:
nu = nu/(Cx*Cx/Ct)
dx = dx/Cx
dt = dt/Ct
rho_l = rho_l/(Cm/Cx**3)
dPdx = dPdx/(Cm/(Cx**2*Ct**2))
u_mean = u_mean/(Cx/Ct)

w = np.array([4.0/9.0,1.0/9.0,1.0/9.0,1.0/9.0,1.0/9.0,1.0/36.0,1.0/36.0,1.0/36.0,1.0/36.0])#weights
c = dx/dt#Lattice speed
cx = c*np.array([0, 1, 0, -1, 0, 1, -1, -1, 1])#Lattice velocity - x
cy = c*np.array([0, 0, 1, 0, -1, 1, 1, -1, -1])#Lattice velocity - y
cs2 = (1.0/3.0)*c*c#Square sound speed
tau = nu/cs2 + 0.50*dt
print('\u03C4 = ',tau)


# Initialization
#Link-wise variables:
rho_lw = np.zeros((ny_lw+1,nx_lw+1))#Density array
u_lw = np.zeros((ny_lw+1,nx_lw+1))#x-velocity array
v_lw = np.zeros((ny_lw+1,nx_lw+1))#y-velocity array
x_lw = np.zeros(nx_lw+1)#Spatial array
y_lw = np.zeros(ny_lw+1)#Spatial array
f_lw = np.zeros((ny_lw+1,nx_lw+1,9))#Distribution functions
feq_lw = np.zeros((ny_lw+1,nx_lw+1,9))
fpos_lw = np.zeros((ny_lw+1,nx_lw+1,9))#Post-collision distribution functions
for i in range(nx_lw+1):
    for j in range(ny_lw+1):
        rho_lw[j,i] = rho_l
        x_lw[i] = (i + 0.50)*dx
        y_lw[j] = (j + 0.50)*dx
        for k in range(9):
            u_u = u_lw[j,i]*u_lw[j,i] + v_lw[j,i]*v_lw[j,i]#u*u
            u_c = u_lw[j,i]*cx[k] + v_lw[j,i]*cy[k]#u*c
            feq_lw[j,i,k] = w[k]*rho_lw[j,i]*(1 + u_c/cs2 + u_c*u_c/(2*cs2*cs2) - u_u/(2*cs2))#Equilibrium distribution functions
            f_lw[j,i,k] = feq_lw[j,i,k]

#Wet-node variables:
rho_wn = np.zeros((ny_wn+1,nx_wn+1))#Temperature array
u_wn = np.zeros((ny_wn+1,nx_wn+1))#x-velocity array
v_wn = np.zeros((ny_wn+1,nx_wn+1))#y-velocity array
x_wn = np.zeros(nx_wn+1)#Spatial array
y_wn = np.zeros(ny_wn+1)#Spatial array
f_wn = np.zeros((ny_wn+1,nx_wn+1,9))#Distribution functions
feq_wn = np.zeros((ny_wn+1,nx_wn+1,9))
fpos_wn = np.zeros((ny_wn+1,nx_wn+1,9))#Post-collision distribution functions
for i in range(nx_wn+1):
    for j in range(ny_wn+1):
        rho_wn[j,i] = rho_l
        x_wn[i] = i*dx
        y_wn[j] = j*dx
        for k in range(9):
            u_u = u_wn[j,i]*u_wn[j,i] + v_wn[j,i]*v_wn[j,i]#u*u
            u_c = u_wn[j,i]*cx[k] + v_wn[j,i]*cy[k]#u*c
            feq_wn[j,i,k] = w[k]*rho_wn[j,i]*(1 + u_c/cs2 + u_c*u_c/(2*cs2*cs2) - u_u/(2*cs2))#Equilibrium distribution functions
            f_wn[j,i,k] = feq_wn[j,i,k]


step = 0
while step <10000:
    step += 1
    #Link-wise approach:

    #Collision:
    for i in range(nx_lw+1):
        for j in range(ny_lw+1):
            for k in range(9):
                u_u = u_lw[j,i]*u_lw[j,i] + v_lw[j,i]*v_lw[j,i]#u*u
                u_c = u_lw[j,i]*cx[k] + v_lw[j,i]*cy[k]#u*c
                Sfi = (1 - dt/(2*tau))*w[k]*((cx[k] - u_lw[j,i])/cs2 + cx[k]*u_c/(cs2*cs2))*dPdx
                feq_lw[j,i,k] = w[k]*rho_lw[j,i]*(1 + u_c/cs2 + u_c*u_c/(2*cs2*cs2) - u_u/(2*cs2))
                fpos_lw[j,i,k] = f_lw[j,i,k] + (dt/tau)*(feq_lw[j,i,k] - f_lw[j,i,k]) + Sfi*dt

    #Streaming:
    for i in range(nx_lw+1):
        for j in range(ny_lw+1):
            for k in range(9):
                inext = i + int(cx[k]*dt)
                jnext = j + int(cy[k]*dt)
                #Condições periódicas em x:
                if inext>nx_lw:
                    inext = 0
                elif inext<0:
                    inext = nx_lw
                if jnext>=0 and jnext<=ny_lw:#Excluding boundary conditions
                    f_lw[jnext,inext,k] = fpos_lw[j,i,k]

    #Boundary conditions:
    for i in range(nx_lw+1):
        #Top wall:
        f_lw[ny_lw,i,4] = fpos_lw[ny_lw,i,2]#Bounce-back rule
        f_lw[ny_lw,i,7] = fpos_lw[ny_lw,i,5]#Bounce-back rule
        f_lw[ny_lw,i,8] = fpos_lw[ny_lw,i,6]#Bounce-back rule

        #Bottom wall:
        f_lw[0,i,2] = fpos_lw[0,i,4]#Bounce-back rule
        f_lw[0,i,5] = fpos_lw[0,i,7]#Bounce-back rule
        f_lw[0,i,6] = fpos_lw[0,i,8]#Bounce-back rule

    #Macroscopic temperature (zeroth moment of f):
    for i in range(nx_lw+1):
        for j in range(ny_lw+1):
            rho_lw[j,i] = f_lw[j,i,0] + f_lw[j,i,1] + f_lw[j,i,2] + f_lw[j,i,3] + f_lw[j,i,4] + f_lw[j,i,5] + f_lw[j,i,6] + f_lw[j,i,7] + f_lw[j,i,8]
            u_lw[j,i] = (f_lw[j,i,0]*cx[0] + f_lw[j,i,1]*cx[1] + f_lw[j,i,2]*cx[2] + f_lw[j,i,3]*cx[3] + f_lw[j,i,4]*cx[4] + f_lw[j,i,5]*cx[5] + f_lw[j,i,6]*cx[6] + f_lw[j,i,7]*cx[7] + f_lw[j,i,8]*cx[8] + 0.50*dt*dPdx)/rho_lw[j,i]
            v_lw[j,i] = (f_lw[j,i,0]*cy[0] + f_lw[j,i,1]*cy[1] + f_lw[j,i,2]*cy[2] + f_lw[j,i,3]*cy[3] + f_lw[j,i,4]*cy[4] + f_lw[j,i,5]*cy[5] + f_lw[j,i,6]*cy[6] + f_lw[j,i,7]*cy[7] + f_lw[j,i,8]*cy[8])/rho_lw[j,i]
    #----------------------------------------------------------------------------
    #Wet-node approach:


# Time Looping
    #Collision:
    for i in range(nx_wn+1):
        for j in range(ny_wn+1):
            for k in range(9):
                u_u = u_wn[j,i]*u_wn[j,i] + v_wn[j,i]*v_wn[j,i]#u*u
                u_c = u_wn[j,i]*cx[k] + v_wn[j,i]*cy[k]#u*c
                Sfi = (1 - dt/(2*tau))*w[k]*((cx[k] - u_wn[j,i])/cs2 + cx[k]*u_c/(cs2*cs2))*dPdx
                feq_wn[j,i,k] = w[k]*rho_wn[j,i]*(1 + u_c/cs2 + u_c*u_c/(2*cs2*cs2) - u_u/(2*cs2))
                fpos_wn[j,i,k] = f_wn[j,i,k] + (dt/tau)*(feq_wn[j,i,k] - f_wn[j,i,k]) + Sfi*dt

    #Streaming:
    for i in range(nx_wn+1):
        for j in range(ny_wn+1):
            for k in range(9):
                inext = i + int(cx[k]*dt)
                jnext = j + int(cy[k]*dt)
                #Periodic conditions in x:
                if inext>nx_wn:
                    inext = 0
                elif inext<0:
                    inext = nx_wn
                if jnext>=0 and jnext<=ny_wn:#Excluding boundary conditions
                    f_wn[jnext,inext,k] = fpos_wn[j,i,k]

    #Boundary conditions:
    for i in range(nx_wn+1):
        #Top wall:
        f_wn[ny_wn,i,4] = f_wn[ny_wn,i,2]
        f_wn[ny_wn,i,7] = f_wn[ny_wn,i,5]
        f_wn[ny_wn,i,8] = f_wn[ny_wn,i,6]

        #Bottom wall:
        f_wn[0,i,2] = f_wn[0,i,4]
        f_wn[0,i,5] = f_wn[0,i,7]
        f_wn[0,i,6] = f_wn[0,i,8]
    #Because of periodic boundary conditions, corners are already satisfied

    #Macroscopic temperature (zeroth moment of f):
    for i in range(nx_wn+1):
        for j in range(ny_wn+1):
            rho_wn[j,i] = f_wn[j,i,0] + f_wn[j,i,1] + f_wn[j,i,2] + f_wn[j,i,3] + f_wn[j,i,4] + f_wn[j,i,5] + f_wn[j,i,6] + f_wn[j,i,7] + f_wn[j,i,8]
            u_wn[j,i] = (f_wn[j,i,0]*cx[0] + f_wn[j,i,1]*cx[1] + f_wn[j,i,2]*cx[2] + f_wn[j,i,3]*cx[3] + f_wn[j,i,4]*cx[4] + f_wn[j,i,5]*cx[5] + f_wn[j,i,6]*cx[6] + f_wn[j,i,7]*cx[7] + f_wn[j,i,8]*cx[8] + 0.50*dt*dPdx)/rho_wn[j,i]
            v_wn[j,i] = (f_wn[j,i,0]*cy[0] + f_wn[j,i,1]*cy[1] + f_wn[j,i,2]*cy[2] + f_wn[j,i,3]*cy[3] + f_wn[j,i,4]*cy[4] + f_wn[j,i,5]*cy[5] + f_wn[j,i,6]*cy[6] + f_wn[j,i,7]*cy[7] + f_wn[j,i,8]*cy[8])/rho_wn[j,i]


# Re-dimensionalizing:
#Results:
x_lw = x_lw*Cx
y_lw = y_lw*Cx
rho_lw = rho_lw*Cm/Cx**3
u_lw = u_lw*Cx/Ct
v_lw = v_lw*Cx/Ct
x_wn = x_wn*Cx
y_wn = y_wn*Cx
rho_wn = rho_wn*Cm/Cx**3
u_wn = u_wn*Cx/Ct
v_wn = v_wn*Cx/Ct

#Other variables:
nu = nu*(Cx*Cx/Ct)
dx = dx*Cx
dt = dt*Ct
rho_l = rho_l*(Cm/Cx**3)
dPdx = dPdx*(Cm/(Cx**2*Ct**2))
u_mean = u_mean*(Cx/Ct)


na = 101
ya = np.linspace(0.0,D,na)
ua = (dPdx*D**2/(2*rho_l*nu))*(ya/D - ya*ya/D**2)

plt.figure()
plt.plot(y_wn,u_wn[:,int(nx_wn/2)],'b.',markerfacecolor='none',label = 'LBM (wet-node)')
plt.plot(y_lw,u_lw[:,int((nx_lw+1)/2)],'ro',markerfacecolor='none',label = 'LBM (link-wise)')
plt.plot(ya,ua,'b-',label = 'Analítico')
plt.ylabel('u(m/s)')
plt.xlabel('y (m)')
plt.grid(True, 'major', color='0')
plt.legend(loc='best', shadow=True, framealpha=1)

plt.show()