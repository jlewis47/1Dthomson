import numpy as np
import matplotlib.pyplot as plt
import scipy.stats as st

injected = np.genfromtxt('sphere_1100-emiss.txt',skip_header=1,usecols=[1,2])

# fig,ax = plt.subplots(1,2,sharex=False,sharey=True,layout="constrained")
fig,ax = plt.subplots(1,1,sharex=False,sharey=True,layout="constrained")


# dx=15 #ang
# dx=50 #ang
dx=100 #ang


# mode='ang'
mode='vel'


line1=6562.8
# line2=4861.3


# for fname in ["output_3_result.dat","output_243_result.dat","output_293_result.dat","result.dat"]:
# for fname in ["output_283_result.dat","output_289_result.dat","result.dat"]:
# for fname in ["output_398_result.dat","output_526_result.dat","result.dat"]:
# for fname in ["output_99_result.dat","output_499_result.dat","output_999_result.dat","output_1499_result.dat","result.dat"]:
for fname in ["result.dat"]:

    dat = np.genfromtxt(fname,skip_header=1)
    # dat = np.genfromtxt('result.dat',skip_header=1)
    # dat = np.genfromtxt('output_3_result.dat',skip_header=1)
    # dat = np.genfromtxt('output_73_result.dat',skip_header=1)
    # dat = np.genfromtxt('output_243_result.dat',skip_header=1)
    # dat = np.genfromtxt('output_274_result.dat',skip_header=1)
    # dat = np.genfromtxt('output_293_result.dat',skip_header=1)


    if mode == 'ang':

        win1=line1-dx,line1+dx
        # win2=line2-dx,line2+dx
        x1=dat[:,0]
        # x2=dat[:,0]
        fig.supxlabel('wavelength, Angstrom')


    else:

        dx1 = abs(3e5*(line1/(line1+dx)-1))
        # dx2 = abs(3e5*(line2/(line2+dx)-1))

        x1=3e5*(line1/dat[:,0]-1)
        # x2=3e5*(ctr2/dat[:,0]-1)

        ctr1=0
        # ctr2=0
        win1=ctr1-dx1,ctr1+dx1
        # win2=ctr2-dx2,ctr2+dx2
        fig.supxlabel('velocity, km/s')

    # print(injected.sum(axis=0))

    # ax.plot(x1,dat[:,1])
    ax.plot(x1,dat[:,1]/dat[:,1].max())
    # ax.plot(x1,dat[:,1]/injected[:,0].sum())

    # ax[0].plot(x1,dat[:,1])
    # ax[0].plot(x1,dat[:,1]/injected[:,0].sum())
    # ax[0].scatter(ctr1,i
    # njected[:,0].sum(),c='k',marker='_')
    # ax[0].set_xlim(win1)

    # ax[1].plot(x2,dat[:,1])
    # ax[1].plot(x2,dat[:,1]/injected[:,1].sum())
    # ax[1].scatter(ctr2,i
    # njected[:,1].sum(),c='k',marker='_')
    # ax[1].set_xlim(win2)

ax.set_xlim(win1)
ax.set_yscale('log')
# fig.supylabel(r'flux, erg/s/cm$^{3}$/Angstrom')
fig.supylabel('flux normalized by peak')
# fig.supylabel('flux/injected at line centre')
# ax[0].set_yscale('log')


fig.savefig('result.png')


fig,ax = plt.subplots(2,1,sharex=True,layout='constrained')
fig_sca,ax_sca = plt.subplots(layout='constrained')

pos_bins= np.logspace(4,16,300)
sca_bins = np.linspace(0,50,50)

# for fname in ["output_99_photons.dat","output_249_photons.dat","output_499_photons.dat","output_749_photons.dat","photons.dat"]:
# for fname in ["output_99_photons.dat","output_499_photons.dat","output_999_photons.dat","output_1499_photons.dat","photons.dat"]:
for fname in ["photons.dat"]:

    dat_photons = np.genfromtxt(fname,skip_header=1)
    ax[0].scatter(dat_photons[:,0],dat_photons[:,2],alpha=0.33)

    counts = st.binned_statistic(dat_photons[:,0],dat_photons[:,0],'count',bins=pos_bins).statistic
    counts /= counts.sum()
    ax[1].plot(pos_bins[1:],counts)

    counts = st.binned_statistic(dat_photons[:,3],dat_photons[:,3],'count',bins=sca_bins).statistic
    counts /= counts.sum()
    ax_sca.plot(sca_bins[1:],counts)
    ax_sca.axvline(dat_photons[:,3].sum()/len(dat_photons[:,3]),c='k',ls='--')

ax[0].axhline(line1,c='k',ls=':')

ax[0].set_xscale('log')
ax[1].set_xscale('log')
ax[1].set_yscale('log')

# ax[1].set_ylim(1e-3,1.0)

ax[1].set_xlabel('pos, cm')
ax[0].set_ylabel('Wavelength, Angstrom')
ax[1].set_ylabel('Fraction of photons')

fig.savefig('photon_evol')

ax_sca.set_xlabel('Number of scatterings')
ax_sca.set_yscale('log')
ax_sca.set_ylabel('Fraction of photons')

fig_sca.savefig('distr_scatter')