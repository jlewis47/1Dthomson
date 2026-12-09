import numpy as np
import matplotlib.pyplot as plt


dat = np.genfromtxt('result.dat',skip_header=1)

injected = np.genfromtxt('sphere_1100-emiss.txt',skip_header=1,usecols=[1,2])

fig,ax = plt.subplots(1,2,sharex=False,sharey=True,layout="constrained")

dx=30

ctr1=4861.3
ctr2=6562.8

win1=ctr1-dx,ctr1+dx
win2=ctr2-dx,ctr2+dx

# print(injected.sum(axis=0))

ax[0].plot(dat[:,0],dat[:,1])
# ax[0].plot(dat[:,0],dat[:,1]/injected[:,0].sum())
ax[0].scatter(ctr1,injected[:,0].sum(),c='k',marker='_')
ax[0].set_xlim(win1)
ax[1].plot(dat[:,0],dat[:,1])
# ax[1].plot(dat[:,0],dat[:,1]/injected[:,1].sum())
ax[1].scatter(ctr2,injected[:,1].sum(),c='k',marker='_')
ax[1].set_xlim(win2)
fig.supxlabel('wavelength, Angstrom')
fig.supylabel(r'flux, erg/s/cm$^{3}$/Angstrom')
# fig.supylabel('flux/injected at line centre')
ax[0].set_yscale('log')

fig.savefig('result.png')