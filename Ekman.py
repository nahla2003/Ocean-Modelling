import matplotlib.pyplot as plt
import numpy as np
dmax=500
dz=1
phi=20
az=1.0e-3
uw=0
vw=10
ro_air=1.2
ro_sea=1025
cd=1.3e-3 
tx=ro_air*cd*((np.sqrt(uw**2+vw**2))*uw)
ty=ro_air*cd*((np.sqrt(uw**2+vw**2))*vw)
tmax=5*24*3600
dt=10
omega=7.29e-5
f=2*omega*np.sin(phi)
z=np.arange(0,dmax+dz,dz)
nz=len(z)
nt=int(tmax/dt)
u0=np.zeros(nz)
v0=np.zeros(nz)
u=u0.copy()
v=v0.copy()
t=0
for n in range(nt):
    print('time=',t/(3600*24),'days')
    t=t+dt
    u[0]=u0[1]+(tx*dz)/(az)
    v[0]=v0[1]+(ty*dz)/(az)
    u[-1]=0
    v[-1]=0
    for k in range(1,nz-1):
        u[k]=u0[k]+(dt*f*v0[k])+(az*dt)/(dz**2)*(u0[k+1]+u0[k-1]-2*u0[k])
        v[k]=v0[k]-(dt*f*u0[k])+(az*dt)/(dz**2)*(v0[k+1]+v0[k-1]-2*v0[k])
        u0=u.copy()
        v0=v.copy()
plt.plot(u0,-z,label='u')
plt.plot(v0,-z,label='v')
plt.legend()
plt.show()