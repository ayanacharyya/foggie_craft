#
#	Plotting functions
#
#								AB, August 2024
#
#	Function list
#
#
#	--------------------------	Import modules	---------------------------
from craft_utils import *
import scipy.stats as spst
import statsmodels.api as stm
from matplotlib import colors
from matplotlib.ticker import MultipleLocator

setup_plot_style()

#	----------------------------------------------------------------------------------------------------------
def plot_nerad(cubes, inc_ranges, title, outfile, fig_size, hide=False, subtitle='', given_ax=None, fortalk=False):
    #	Plot Radial profile of ne within the inclination range

    if given_ax is None:
        fig 	= plt.figure(figsize=(1.2 * fig_size, fig_size))
        ax	 	= fig.add_axes([0.17,0.15,0.82,0.84])
    else:
        ax = given_ax
    
    # ------------loop over inclination ranges-----------------
    for i, inc_range in enumerate(inc_ranges):
        binned_ne	= np.zeros((len(radbins)-1, 6), dtype=np.float32)		
        binrelnes	= []

        for cube in cubes:
            relinds	= np.where((cube.inclination - np.deg2rad(inc_range[0]))*(cube.inclination - np.deg2rad(inc_range[1])) <= 0.0)	
            relne	= cube.neincrad[relinds]
            binrelnes.append(relne)				

        binrelne	= np.concatenate(binrelnes, axis=0)

        #	The ugly binning in radius
        for k in range (0,len(radbins)-1):
            rel2inds		= np.where((cubes[0].radkpc - radbins[k]) * (cubes[0].radkpc - radbins[k+1]) <= 0.0)
            binned_ne[k,0]	= np.nanmedian(cubes[0].radkpc[rel2inds]) #(radbins[k]+radbins[k+1])/2.0
            binned_ne[k,1:6]= np.percentile(binrelne[:,rel2inds], (16, 25, 50, 75, 84))

        ax.fill_between(binned_ne[:,0], binned_ne[:,1], binned_ne[:,5], color=shlist[i],alpha=0.1)
        #ax.plot(binned_ne[:,0], binned_ne[:,1], colist[i]+'--', lw=0.5)
        #ax.plot(binned_ne[:,0], binned_ne[:,5], colist[i]+'--', lw=0.5)
        ax.plot(binned_ne[:,0], binned_ne[:,3], clist[i]+marklist[i], markersize=6, fillstyle="none", \
        label="%d$^{\circ}-$%d$^{\circ}$"%(inc_range[0],inc_range[1]))

    ax.legend(loc="lower left",frameon=False)
    #ax.set_xlim([-1,205])
    #ax.set_ylim([3.5e-6,1.5])

    ax.text(x=0.3, y=0.8, s=title, ha='left', va='bottom', transform=ax.transAxes)
    ax.text(x=0.3, y=0.9, s=subtitle, ha='left', va='bottom', transform=ax.transAxes)

    ax.set_yscale('log')
    ax.set_xscale('log')
    ax.set_xlabel('Radius (kpc)')
    ax.set_ylabel('$n_e$ (cm$^{-3}$)')

    if given_ax is None:
        figname = Path(outfile)
        save_fig(fig, figname.parent, figname.name, fortalk=fortalk)
        if hide: plt.close()
        else: plt.show(block=False)

    return ax

#	----------------------------------------------------------------------------------------------------------	
def pltdm_ind_imf_2d(df, lsm, sfr, inc_range, redshift, outfilename, fig_size, hide=False, bin_col1='impf', bin_col2='distmaj', data_col='losdm', given_ax=None, fortalk=False):
	#	Plot LoSDM vs impact factor and dmaj_proj for a given inclination range 

    percentiles = [16, 25, 50, 75, 84]
    maps = {}
    
    for p in percentiles:
        ret = binned_statistic_2d(df[bin_col1], df[bin_col2], df[data_col], statistic=lambda x, p_val=p: np.nanpercentile(x, p_val) if len(x) > 0 else np.nan, bins=[impbinegs, impbinegs])
        maps[f'p{p}'] = ret.statistic

    medianc1= binned_statistic_2d(df[bin_col1], df[bin_col2], df[bin_col1], statistic='median', bins=[impbinegs, impbinegs]).statistic
    medianc2= binned_statistic_2d(df[bin_col1], df[bin_col2], df[bin_col2], statistic='median', bins=[impbinegs, impbinegs]).statistic

    dmavg	= maps['p50']	
    dmdiff	= maps['p84'] - maps['p16']
    
    # ------------plot the profile----------
    if given_ax is None:
        '''
        fig 	= plt.figure(figsize=(2.6 * fig_size, fig_size))
        ax1	 	= fig.add_axes([0.05,0.12,0.30,0.72])
        ax1c	= fig.add_axes([0.05,0.83,0.30,0.02])

        ax2	 	= fig.add_axes([0.35,0.12,0.30,0.72])
        ax2c	= fig.add_axes([0.35,0.83,0.30,0.02])

        ax3	 	= fig.add_axes([0.65,0.12,0.30,0.72])
        ax3c	= fig.add_axes([0.65,0.83,0.30,0.02])
        '''
        '''
        fig 	= plt.figure(figsize=(1.8 * fig_size, fig_size))
        ax1	 	= fig.add_axes([0.1,0.12,0.43,0.72])
        ax1c	= fig.add_axes([0.1,0.83,0.43,0.02])

        ax2	 	= fig.add_axes([0.55,0.12,0.43,0.72])
        ax2c	= fig.add_axes([0.55,0.83,0.43,0.02])
        '''
        
        fig 	= plt.figure(figsize=(2.6 * fig_size, fig_size))
        ax1	 	= fig.add_axes([0.07,0.12,0.28,0.72])
        ax1c	= fig.add_axes([0.07,0.83,0.28,0.02])

        ax2	 	= fig.add_axes([0.35,0.12,0.28,0.72])
        ax2c	= fig.add_axes([0.35,0.83,0.28,0.02])

        ax3	 	= fig.add_axes([0.70,0.12,0.28,0.70])

    else:
        ax1, ax2, ax3 = given_ax
    
    # ---------2D fitting------------------
    #impbincen = (impbinegs[:-1] + impbinegs[1:])/2
    #X, Y = np.meshgrid(impbincen, impbincen)
    X, Y    = medianc1,medianc2
    flat_pairs = np.column_stack((X.ravel(), Y.ravel()))

    dmavg_flat = dmavg.flatten()
    coords_flat = flat_pairs

    good_indices = np.isfinite(dmavg_flat) # this is to discard potential NaN bins before fitting
    dmavg_flat = dmavg_flat[good_indices]
    coords_flat = coords_flat[good_indices]

    popt,pcov	= curve_fit(schechter_2d, coords_flat.T, dmavg_flat,  p0=(1.0, 10.0, 10.0, 100, 100)) # rx0, ry0, D0
    #popt,pcov	= curve_fit(logpower2d, coords_flat.T, np.log10(dmavg_flat),  p0=(2.0, -0.5, -0.5)) # rx0, ry0, D0
    #popt,pcov   = fitaplane(coords_flat.T, np.log10(dmavg_flat))
    perr 		= np.sqrt(np.diag(pcov))
    
    for ind in range(len(popt)):
        print(f'{popt[ind]} +/- {perr[ind]}')

    dmfit = schechter_2d(flat_pairs.T, *popt).reshape(np.shape(dmavg))
    #dmfit = 10**logpower2d(flat_pairs.T, *popt).reshape(np.shape(dmavg))
    dmres = (dmavg - dmfit)

    # -------------------display median data---------------
    med	= ax1.imshow(dmavg.transpose(), origin='lower', interpolation='none', aspect='auto', cmap="Blues", norm=colors.PowerNorm(gamma=0.5, vmin=0, vmax=400)) # the transpose() is to swap rmin and rmaj
    
    # -------------------display scatter data---------------
    scatter = ax2.imshow(dmdiff.transpose(), origin='lower', interpolation='none', aspect='auto', cmap="Blues", norm=colors.PowerNorm(gamma=0.5, vmin=0, vmax=400))

    # -------------------display fit residuals---------------
    #residual = ax3.imshow(dmres, origin='lower', interpolation='none', aspect='auto', cmap="rainbow", norm=colors.PowerNorm(gamma=1))

    # ---------double 1D plotting: aking a thin slice along each direction and radially plotting------------------
    impbincen = (impbinegs[:-1] + impbinegs[1:])/2

    ax3.fill_between(impbincen, dmavg[0,:] - dmdiff[0,:]/2, dmavg[0,:] + dmdiff[0,:]/2, color='aqua', alpha=0.2)
    ax3.plot(impbincen, dmavg[0,:], c='cornflowerblue', marker='s', markersize=6, label=r'$r_{min}$')

    ax3.fill_between(impbincen, dmavg[:,0] - dmdiff[:,0]/2, dmavg[:,0] + dmdiff[:,0]/2, color='coral', alpha=0.2)
    ax3.plot(impbincen, dmavg[:,0], c='salmon', marker='s', markersize=6, label=r'$r_{maj}$')

    ax3.legend(loc='best')

    # ---------double 1D fitting: aking a thin slice along each direction and radially fitting------------------
    '''
    dmavg_slice_x   = dmavg[0,:]
    good_indices_x  = np.isfinite(dmavg_slice_x)
    dmavg_slice_x   = dmavg_slice_x[good_indices_x]
    coords_x        = (medianc1[0])[good_indices_x]
    popt_x, pcov_x	= curve_fit(schechter_log, coords_x, np.log10(dmavg_slice_x), p0=(1.0, 10.0, 100.0, 100.0)) # r0, D0
    #popt_x, pcov_x  = np.polyfit(np.log10(coords_x), np.log10(dmavg_slice_x), 0, cov=True)
    perr_x 		    = np.sqrt(np.diag(pcov_x))
    rx0_indep, e_rx0_indep = popt_x[0], perr_x[0]

    dmavg_slice_y = dmavg[:,0]
    good_indices_y = np.isfinite(dmavg_slice_y)
    dmavg_slice_y = dmavg_slice_y[good_indices_y]
    coords_y = (medianc2[0])[good_indices_y]
    popt_y, pcov_y	= curve_fit(schechter_log, coords_y, np.log10(dmavg_slice_y), p0=(1.0, 10.0, 100.0, 100.0)) # r0, D0
    #popt_y, pcov_y  = np.polyfit(np.log10(coords_y), np.log10(dmavg_slice_y), 0, cov=True)
    perr_y 		= np.sqrt(np.diag(pcov_y))
    ry0_indep, e_ry0_indep = popt_y[0], perr_y[0]
    '''
    rx0_indep, e_rx0_indep, ry0_indep, e_ry0_indep = [np.nan] * 4

    # --------------plot annotations---------------------
    label_dict = {'distmaj': r'$r_{min}$ (kpc)',
                  'distmin': r'$r_{maj}$ (kpc)',
                  'impf': 'Impact factor (kpc)',
                  }
    
    ax1.text(x=0, y=len(impbinegs) - 2, s="Median")
    # ax1.text(x=0, y=len(impbinegs) - 3, s="z = %.1f"%redshift)
    # ax1.text(x=0, y=len(impbinegs) - 3.8, s="log ($M_* / M_{\odot}$) = %.2f"%lsm)
    # ax1.text(x=0, y=len(impbinegs) - 4.6, s="SFR = %.2f $M_{\odot} yr^{-1}$"%sfr)
    ax1.set_xticks(np.arange(0,len(impbinegs) - 1, 1) - 0.5,impbinegs[:-1])
    ax1.set_yticks(np.arange(0,len(impbinegs) - 1, 1) - 0.5,impbinegs[:-1])
    ax1.set_xlabel(label_dict[bin_col1])
    ax1.set_ylabel(label_dict[bin_col2])

    ax2.text(x=0, y=len(impbinegs) - 1-1, s="Scatter")
    # ax2.text(x=0, y=len(impbinegs) - 1-2, s="%.1f$^{\circ}$ < i < %.1f$^{\circ}$"%(inc_range[0],inc_range[1]))
    ax2.set_xticks(np.arange(0,len(impbinegs) - 1, 1) - 0.5,impbinegs[:-1])
    ax2.set_yticks(np.arange(0,len(impbinegs) - 1, 1) - 0.5,impbinegs[:-1])
    ax2.set_yticklabels([])
    ax2.set_xlabel(label_dict[bin_col1])
    '''
    ax3.text(x=0, y=len(impbinegs) - 1-1, s="Best fit residuals")
    #ax3.text(x=0, y=len(impbinegs) - 1-2, s=f'rx0_indep = {rx0_indep:.1f} +/- {e_rx0_indep:.1f}')
    #ax3.text(x=0, y=len(impbinegs) - 1-3, s=f'ry0_indep = {ry0_indep:.1f} +/- {e_ry0_indep:.1f}')
    ax3.set_xticks(np.arange(0,len(impbinegs) - 1, 1) - 0.5,impbinegs[:-1])
    ax3.set_yticks(np.arange(0,len(impbinegs) - 1, 1) - 0.5,impbinegs[:-1])
    ax3.set_yticklabels([])
    ax3.set_xlabel(label_dict[bin_col1])
    '''

    ax3.text(x=0.45, y=0.7, s="%.1f$^{\circ}$ < i < %.1f$^{\circ}$"%(inc_range[0],inc_range[1]), transform=ax3.transAxes, weight='bold')
    #ax3.text(x=0.45, y=0.7, s="z = %.2f"%redshift, transform=ax3.transAxes)
    ax3.text(x=0.45, y=0.5, s="log ($M_* / M_{\odot}$) = %.2f"%lsm, transform=ax3.transAxes)
    ax3.text(x=0.45, y=0.4, s="SFR = %.2f $M_{\odot} yr^{-1}$"%sfr, transform=ax3.transAxes)

    ax3.set_ylim(0, 410)
    ax3.set_xscale('log', base=2)
    #ax3.set_yscale('log')
    ax3.set_xticks(impbincen, impbincen)
    #ax3.set_yticks(dm_ticks, dm_ticks)
    ax3.set_xlabel('Radius (kpc)')
    ax3.set_ylabel('DM (pc cm$^{-3}$)')

    # ------------annotating colorbars-------------------
    dm_ticks = [25, 50, 100, 200, 300]
    fig.colorbar(med, cax=ax1c, label="DM (pc cm$^{-3}$)", orientation='horizontal', location='top', ticks=dm_ticks)
    fig.colorbar(scatter, cax=ax2c, label="DM (pc cm$^{-3}$)", orientation='horizontal', location='top', ticks=dm_ticks)	
    #fig.colorbar(residual, cax=ax3c, label="DM (pc cm$^{-3}$)", orientation='horizontal', location='top')

    if given_ax is None:
        figname = Path(outfilename + ".png")
        save_fig(fig, figname.parent, figname.name, fortalk=fortalk)
        if hide: plt.close()
        else: plt.show(block=False)

    return popt, perr, rx0_indep, e_rx0_indep, ry0_indep, e_ry0_indep

#	----------------------------------------------------------------------------------------------------------	
def pltdm_ind_imf_1d(df, lsm, sfr, parlims, outfilename, fig_size, hide=False, bin_col='impf', data_col='losdm', given_ax=None, nobj=None, lsfr_lims=None, fortalk=False, multifit_par_filename=None, redshift=None, incrange=None, low_mass=False):
	#	Plot LoSDM vs impact factor for a given inclination range 
	
    indices = np.where(impbinegs < df[bin_col].max())[0]
    impbinegs_short = impbinegs #[indices]
    start_impbinegs_indices = 1
    
    df['bin'] = pd.cut(df[bin_col], bins=impbinegs_short, include_lowest=True)
    percentiles = [0.16, 0.25, 0.50, 0.75, 0.84] # Quantiles are 0 to 1 (so 16th percentile is 0.16)
    stats = df.groupby('bin')[data_col].quantile(percentiles).unstack()
    
    stats.columns = [f'p{int(p*100)}' for p in percentiles]
    #for col in stats.columns: stats[col] *= 0.5
    #stats = stats[np.isfinite(stats['p50'])]

    dmavg	= stats['p50']
    dmlower	= stats['p50'] - stats['p16']
    dmhier	= stats['p84'] - stats['p50']

    impx	= df.groupby('bin')[bin_col].quantile(0.50)

    impx_fit = impx     #[start_impbinegs_indices:]
    dmavg_fit = dmavg   #[start_impbinegs_indices:]

    if low_mass: # then fit only one (i.e., disk) component, without core
        popt,pcov	= curve_fit(schechter_log_onlydisk, impx_fit[np.isfinite(dmavg_fit)], np.log10(dmavg_fit[np.isfinite(dmavg_fit)]), p0=(10.0, 100.0), bounds=([0.0, 0.0], [50.0, 1000]))
    else:
        popt,pcov	= curve_fit(schechter_log, impx_fit[np.isfinite(dmavg_fit)], np.log10(dmavg_fit[np.isfinite(dmavg_fit)]), p0=(1.0, 10.0, 100.0, 100.0), bounds=([0.0, 0.0, 0.0, 0.0], [5.0, 50.0, 1000, 1000]))
        #popt,pcov	= np.polyfit(np.log10(impx_fit[np.isfinite(dmavg_fit)]), np.log10(dmavg_fit[np.isfinite(dmavg_fit)]), 1, cov=True)
    perr 	= np.sqrt(np.diag(pcov))
    print(popt,perr)

    # ------------save the profile----------
    data_arr = np.array([impx, dmavg, dmlower, dmhier])
    np.save(outfilename + ".npy", data_arr)

    # ------------plot the profile----------
    if given_ax is None:
        fig 	= plt.figure(figsize=(1.2 * fig_size, fig_size))
        ax	 	= fig.add_axes([0.17,0.15,0.82,0.84])
    else:
        ax = given_ax

    ax.plot(df[bin_col], df[data_col],'co',markersize=1,alpha=0.1,rasterized=True,fillstyle="none")
    ax.errorbar(impx, dmavg, yerr=[dmlower,dmhier],fmt='b*',lw=1,markersize=6,capsize=2)
    limparr      = np.linspace(0,impbinegs_short[-1]+5,1000)

    if low_mass:
        ax.plot(limparr, 10.0**schechter_log_onlydisk(limparr, *popt),'k--',lw=1)
    else:
        ax.plot(limparr, 10.0**schechter_log(limparr, *popt),'k--',lw=1)
        #limparr      = np.linspace(-1,impbinegs_short[-1]+5,100)
        #ax.plot((10.0**limparr), 10.0**np.poly1d(popt)(limparr),'k--',lw=1)
    
    if multifit_par_filename is not None:
        popt_multipar = np.loadtxt(multifit_par_filename)
        fitted_D0 = 10 ** linearxy(np.array([lsm - 10, np.log10(sfr)]), *popt_multipar[0])
        fitted_r0 = 10 ** linearxy(np.array([lsm - 10, np.log10(sfr)]), *popt_multipar[2])
        ax.plot(impx, schechter(impx, *[fitted_r0, fitted_D0]), 'r:',lw=1)

        ax.text(x=0.8*impbinegs_short[1], y=320, s=f"Fitted $D_0$ = {fitted_D0:.1f}", c='r')
        ax.text(x=0.8*impbinegs_short[1], y=200, s=f"Fitted $r_0$ = {fitted_r0:.1f}", c='r')

        fitted_D0_1D = 10 ** np.poly1d(popt_multipar[4][:-1])(np.log10(sfr))
        fitted_r0_1D = 10 ** np.poly1d(popt_multipar[6][:-1])(np.log10(sfr))
        ax.plot(impx, schechter(impx, *[fitted_r0_1D, fitted_D0_1D]), 'g:',lw=1)

        ax.text(x=1.0*impbinegs_short[-5], y=100, s=f"Fitted $D_0$ 1D = {fitted_D0_1D:.1f}", c='g')
        ax.text(x=1.0*impbinegs_short[-5], y=60, s=f"Fitted $r_0$ 1D = {fitted_r0_1D:.1f}", c='g')

    ax.set_xscale("asinh")
    ax.set_yscale("log")
    if low_mass:
        ax.set_ylim([0.1,1100])
        ax.set_xlim([0,impbinegs_short[-2]])
    else:
        ax.set_ylim([0.9,2500])
        ax.set_xlim([0,impbinegs_short[-1]/1.2])
    #ax.set_yticks(dm_ticks, dm_ticks)
    ax.set_ylabel("DM (pc cm$^{-3}$)")	
    if (bin_col=="impf"):
        ax.set_xlabel(r"$r$ (kpc)")
    if (bin_col=="distmaj"):
        ax.set_xlabel(r"$r_{min}$ (kpc)")
    if (bin_col=="distmin"):
        ax.set_xlabel(r"$r_{maj}$ (kpc)")

    if lsfr_lims is None:
        ax.set_xticks(impbinegs_short[:-1], impbinegs_short[:-1])
        nobj_text = '' if nobj is None else f' ({nobj})'
        #ax.text(x=0.4*impbinegs_short[1], y=300, s="%.2f < log ($M_* / M_{\odot}$) < %.2f%s"%(parlims[0],parlims[1], nobj_text))
        ax.text(0.05, 0.90, transform=ax.transAxes, s="log ($M_* / M_{\odot}$) = %.1f"%lsm)
        #ax.text(0.05, 0.04, transform=ax.transAxes, s="SFR = %.1f $M_{\odot} yr^{-1}$"%sfr)
        if low_mass:
            ax.text(0.65, 0.82, transform=ax.transAxes, s="$D_1$ = %.1f $\pm$ %.1f"%(popt[1],perr[1]))
            ax.text(0.65, 0.76, transform=ax.transAxes, s=r"$r_1$ = %.1f $\pm$ %.1f"%(popt[0],perr[0]))
        else:
            ax.text(0.05, 0.10, transform=ax.transAxes, s="$D_0$ = %.1f $\pm$ %.1f"%(popt[2],perr[2]))
            ax.text(0.05, 0.04, transform=ax.transAxes, s=r"$r_0$ = %.2f $\pm$ %.2f"%(popt[0],perr[0]))
            ax.text(0.65, 0.82, transform=ax.transAxes, s="$D_1$ = %.1f $\pm$ %.1f"%(popt[3],perr[3]))
            ax.text(0.65, 0.76, transform=ax.transAxes, s=r"$r_1$ = %.1f $\pm$ %.1f"%(popt[1],perr[1]))
        if redshift is not None:
            ax.text(0.05, 0.84, transform=ax.transAxes, s=f"z={redshift:.2f}")
        if incrange is not None:
            ax.text(0.5, 0.92, transform=ax.transAxes, s=r"%d$^{\circ}$ < i < %d$^{\circ}$"%(incrange[0], incrange[1]), weight="bold")
    else:
        ax.set_xticks(impbinegs_short[1::2], impbinegs_short[1::2])
        nobj_text = ''# if nobj is None else f' ({nobj})'
        ax.text(x=0.4*impbinegs_short[1], y=250, s="log $M_*$ $\in$ [%.1f, %.1f]%s"%(parlims[0],parlims[1], nobj_text))
        ax.text(x=0.4*impbinegs_short[1], y=1, s="log SFR $\in$ [%.1f, %.1f]"%(lsfr_lims[0],lsfr_lims[1]))

    if given_ax is None:
        figname = Path(outfilename + ".pdf")
        save_fig(fig, figname.parent, figname.name, fortalk=fortalk)
        if hide: plt.close()
        else: plt.show()

    if low_mass: # only r1 and D1 were fitted, so need to fill dummy values for r0, D0 before returning popt, perr
        popt = [np.nan, popt[0], np.nan, popt[1]] # originally [r1, D1], now making it [r0, r1, D0, D1] by puttin gdummy values
        perr = [np.nan, perr[0], np.nan, perr[1]]

    return (popt, perr, ax)

#	----------------------------------------------------------------------------------------------------------	
def pltdm_impf_inc_2d(df, outfilename, fig_size, data_col='losdm', redshift_range=None, fortalk=False, hide=False):
	#	Plot LoSDM vs inclination for a given mass-sfr bin 
	    
    df['inc'] = np.cos(np.radians(df['inc']))
    percentiles = [16, 25, 50, 75, 84]
    maps = {}
    bin_col1, bin_col2 ='impf', 'inc' # bin_col1 will be on y-axis
    incbinegs = np.linspace(0, 1, 11)

    for p in percentiles:
        ret = binned_statistic_2d(df[bin_col1], df[bin_col2], df[data_col], 
                                  statistic=lambda x, p_val=p: np.nanpercentile(x, p_val) if len(x) > 0 else np.nan, 
                                  bins=[impbinegs, incbinegs])
        maps[f'p{p}'] = ret.statistic

    dmavg	= maps['p50']	
    
    # ------------plot the profile----------
    fig 	= plt.figure(figsize=(1.1 * fig_size, fig_size))
    ax1	 	= fig.add_axes([0.2,0.13,0.75,0.72])
    ax1c	= fig.add_axes([0.2,0.84,0.75,0.02])
    
    # -------------------display median data---------------
    med	= ax1.imshow(dmavg, origin='lower', interpolation='none', aspect='auto', cmap="managua_r", norm=colors.PowerNorm(gamma=0.5))
    
    # --------------plot annotations---------------------
    label_dict = {'inc': r'$\cos{(i)}$',
                  'impf': 'Impact factor (kpc)',
                  }

    ax1.set_ylim(0, len(impbinegs)-3)
    
    #ax1.text(x=0.98, y=0.98, s=rf'{redshift_range[0]:.1f} $< z \leq$ {redshift_range[1]:.1f}', transform=ax1.transAxes, ha='right', va='top')
    ax1.set_xticks(np.arange(0,len(incbinegs) - 1, 1) - 0.5, [f'{item:.1f}' for item in incbinegs[:-1]])
    ax1.set_yticks(np.arange(0,len(impbinegs) - 1, 1) - 0.5, impbinegs[:-1])
    ax1.set_ylabel(label_dict[bin_col1])
    ax1.set_xlabel(label_dict[bin_col2])


    # ------------annotating colorbars-------------------
    fig.colorbar(med, cax=ax1c, label="DM (pc cm$^{-3}$)", orientation='horizontal', location='top', ticks=[10, 30, 100, 300])	

    figname = Path(outfilename + ".png")
    save_fig(fig, figname.parent, figname.name, fortalk=fortalk)
    if hide: plt.close()
    else: plt.show(block=False)

    return ax1

#	----------------------------------------------------------------------------------------------------------	
def pltdm_ind_imf_1d_cgm(df, lsm, sfr, parlims, outfilename, fig_size, hide=False, bin_col='impf', data_col='losdm', given_ax=None, nobj=None, lsfr_lims=None, fortalk=False, multifit_par_filename=None, redshift=None, incrange=None):
	#	Plot LoSDM vs impact factor for a given inclination range 
	    
    df['bin'] = pd.cut(df[bin_col], bins=impbinegs_cgm, include_lowest=True)
    percentiles = [0.16, 0.25, 0.50, 0.75, 0.84] # Quantiles are 0 to 1 (so 16th percentile is 0.16)
    stats = df.groupby('bin')[data_col].quantile(percentiles).unstack()
    
    stats.columns = [f'p{int(p*100)}' for p in percentiles]

    dmavg	= stats['p50']
    dmlower	= stats['p50'] - stats['p16']
    dmhier	= stats['p84'] - stats['p50']

    impx	= df.groupby('bin')[bin_col].quantile(0.50)

    impx_fit = impx
    dmavg_fit = dmavg

    popt,pcov	= np.polyfit(impx_fit[np.isfinite(dmavg_fit)], np.log(dmavg_fit[np.isfinite(dmavg_fit)]), 1, cov=True)
    perr 		= np.sqrt(np.diag(pcov))
    print(popt,perr)

    # ------------save the profile----------
    data_arr = np.array([impx, dmavg, dmlower, dmhier])
    np.save(outfilename + ".npy", data_arr)

    # ------------plot the profile----------
    if given_ax is None:
        fig 	= plt.figure(figsize=(1.2 * fig_size, fig_size))
        ax	 	= fig.add_axes([0.17,0.15,0.82,0.84])
    else:
        ax = given_ax

    ax.plot(df[bin_col], df[data_col],'co',markersize=1,alpha=0.1,rasterized=True,fillstyle="none")
    ax.errorbar(impx, dmavg, yerr=[dmlower,dmhier],fmt='b*',lw=1,markersize=6,capsize=2)
    limparr      = np.linspace(0,impbinegs_cgm[-1]+5,1000)
    #ax.plot(limparr, 10.0**schechter_log(limparr, *popt),'k--',lw=1)
    ax.plot(limparr, np.exp(np.poly1d(popt)(limparr)),'k--',lw=1)
    
    ax.set_xscale("linear")
    ax.set_yscale("log")

    ax.set_ylim([0.2, 250])
    #ax.set_xlim([0,impbinegs_cgm[-1]/1.2])
    ax.set_xlim([0,impbinegs_cgm[-1]])

    ax.set_xticks(impbinegs_cgm[1::2], [f'{item:.0f}' for item in impbinegs_cgm[1::2]])
    #ax.set_yticks(dm_ticks, dm_ticks)

    ax.set_ylabel("DM (pc cm$^{-3}$)")	
    if (bin_col=="impf"):
        ax.set_xlabel(r"$r$ (kpc)")
    if (bin_col=="distmaj"):
        ax.set_xlabel(r"$r_{min}$ (kpc)")
    if (bin_col=="distmin"):
        ax.set_xlabel(r"$r_{maj}$ (kpc)")

    D0 = unp.exp(ufloat(popt[1], perr[1]))
    r0 = -1./ufloat(popt[0], perr[0])
    ax.text(0.05, 0.10, transform=ax.transAxes, s=r"$D_0$ = %.1f $\pm$ %.1f"%(unp.nominal_values(D0), unp.std_devs(D0)))
    ax.text(0.05, 0.04, transform=ax.transAxes, s=r"$r_0$ = %.2f $\pm$ %.2f"%(unp.nominal_values(r0), unp.std_devs(r0)))
    
    if given_ax is None:
        figname = Path(outfilename + ".pdf")
        save_fig(fig, figname.parent, figname.name, fortalk=fortalk)
        if hide: plt.close()
        else: plt.show()

    return ([unp.nominal_values(r0), unp.nominal_values(D0)], [unp.std_devs(r0), unp.std_devs(D0)], ax)

# ----------------------------------------------------------------------------------------------------------
def plt_dmpars_annotate(ax, xlabel, ylabel, ylim, yticks, popt, perr, madex, yscale_log=False, coeff_label=['D', r'$\gamma$'],rval=None,pval=None):
	#   Annotate the DM0 or r0 vs stellar mass subplot

    if 'D' in ylabel: # for D0
        ax.yaxis.set_major_locator(MultipleLocator(0.5))
    else: # for r0
        ax.yaxis.set_major_locator(MultipleLocator(0.2))

    if "M_*" in xlabel:
        ax.xaxis.set_major_locator(MultipleLocator(0.2))
    else:
        ax.xaxis.set_major_locator(MultipleLocator(0.5))
        
    if yscale_log: ax.set_yscale('log')
    ax.set_ylim(ylim)
    if yticks is not None:
        ax.set_yticks(yticks, yticks)
    ax.set_ylabel(ylabel)

    #ax.set_xlim([8.51,11.49])
    ax.set_xlabel(xlabel)

    if len(popt) <= 2:
        ax.text(x=0.05, y=0.79, s="%s$_{0} = %.2f \pm %.2f$"%(coeff_label[0], popt[1],perr[1]), transform=ax.transAxes)
        ax.text(x=0.05, y=0.86, s="%s $= %.2f \pm %.2f$"%(coeff_label[1], popt[0],perr[0]), transform=ax.transAxes)
    
    ax.text(x=0.05, y=0.93, s=rf"$\sigma$ = {madex:.2f} dex", transform=ax.transAxes)
    ax.text(x=0.75, y=0.93, s=rf"$C_R$ = {rval:.2f}", transform=ax.transAxes)
    #ax.text(x=0.75, y=0.86, s=rf"$p$ = {pval:.4f}", transform=ax.transAxes)

    return ax

#	----------------------------------------------------------------------------------------------------------
def plt_sfms(xdata_arr, ydata_arr, outfilename, fortalk=False):
    '''
    Mass vs SFR plot
    '''

    fillstyle_arr = ['none', 'full']

    fig, ax = plt.subplots(1, figsize=(6, 4), layout='constrained')

    for index in range(len(xdata_arr)):
        xdata = xdata_arr[index]
        ydata = ydata_arr[index]

        ax.plot(xdata, ydata, 'bo', fillstyle=fillstyle_arr[index])
    
    ax = annotate_axes(ax, r"log ($M_*/M_{\odot}$)", r'$\log SFR (M_{\odot}/yr)$', fontsize=8, fontfactor=1)
    
    # ------------save figure-------------
    figname = Path(outfilename + "_sfms.pdf")
    save_fig(fig, figname.parent, figname.name, fortalk=fortalk)

    return fig

#   ----------------------------------------------------------------------------------------------------------
def fit_regres(df_fit, xcol, ycol, regres="linear"):
    match regres:
        case "linear":
            lsr     = spst.linregress(df_fit[xcol], np.log10(df_fit[ycol]), nan_policy='omit')
            print("\n Linear regession: ")
            print(f"r = {lsr.rvalue} p = {lsr.pvalue}")
            print(f"slope = {lsr.slope} +/- {lsr.stderr}")
            print(f"intercept = {lsr.intercept} +/- {lsr.intercept_stderr}")
            popt    = (lsr.slope,lsr.intercept)
            perr    = (lsr.stderr,lsr.intercept_stderr)
        case "siegel":
            lsr     = spst.siegelslopes(np.log10(df_fit[ycol]), x=df_fit[xcol], nan_policy='omit')
            print("\n Siegel regession: ")
            print(f"slope = {lsr.slope}")
            print(f"intercept = {lsr.intercept}")
            popt    = (lsr.slope,lsr.intercept)
            perr    = (np.nan,np.nan)
        case "theils":
            lsr     = spst.theilslopes(np.log10(df_fit[ycol]), x=df_fit[xcol], nan_policy='omit')
            print("\n Theils regession: ")
            print(f"slope = {lsr.slope} [{lsr.low_slope} {lsr.high_slope}]")
            print(f"intercept = {lsr.intercept}")
            popt    = (lsr.slope,lsr.intercept)
            perr    = ((lsr.high_slope-lsr.low_slope)/2,np.nan)
        case "rlm":
            rlmodel = stm.RLM(np.log10(df_fit[ycol]), stm.add_constant(df_fit[xcol]), M=stm.robust.norms.HuberT())
            rlmres  = rlmodel.fit()
            print("\n Statsmodel RLM: ")
            print(f"slope = {rlmres.params[xcol]} +/- {rlmres.bse[xcol]}")
            print(f"intercept = {rlmres.params['const']} +/- {rlmres.bse['const']}")
            popt    = (rlmres.params[xcol],rlmres.params['const'])
            perr    = (rlmres.bse[xcol],rlmres.bse['const'])
        case _:
            print("Unfamiliar regression!")
            print("Define it or use linear/siegel/theils/rlm")
            popt    = np.nan
            popt    = np.nan
    return (popt,perr)

#	----------------------------------------------------------------------------------------------------------
def plt_dmpars_fit_par(df, xcol, ycol, ax, xlabel, ylabel, ylim, yticks, ycol2, ax2, ylabel2, ylim2, yticks2, fit_robust=False, regres=None, outfilename=None, fortalk=False, scale_fit_thresh=5,spc1=None,spc2=None):
    # Fit DM0 or r0 vs log stellar mass
    df = df.sort_values(by=xcol)
    color = 'b' # df['medlsm_offset'] # include this for color-coding by a given column

    # ------------plot SFMS--------------------
    if outfilename is not None:
        mass_col, sfr_col = 'medlsm', 'medsfr'
        fig = plt_sfms([df[mass_col].values, df_fit[mass_col].values], [df[sfr_col].values, df_fit[sfr_col].values], outfilename, fortalk=fortalk)

    # ------------now fitting D0-------------
    df_fit = df.copy()

    # ------------fit the parameter D0----------
    do_fit = True       
    while do_fit:
        if regres is not None:
            popt,perr = fit_regres(df_fit, xcol, ycol, regres=regres)
        else:
            popt,pcov	= np.polyfit(df_fit[xcol], np.log10(df_fit[ycol]), 1, cov=True)
            perr 		= np.sqrt(np.diag(pcov))

        dm0fit		= np.poly1d(popt)
        df_fit['devdex']		= np.log10(df_fit[ycol]) - dm0fit(df_fit[xcol])
        mad		= np.nanmedian(np.abs(df_fit['devdex']))
        sigma		= np.nanstd(df_fit['devdex'])

        df_fit['outlier_fl'] = np.abs(df_fit['devdex']) > scale_fit_thresh * sigma # scale_fit_thresh is in globalpars.py

        if fit_robust and df_fit['outlier_fl'].any():
            unlucky = np.abs(df_fit['devdex']) == np.max(np.abs(df_fit['devdex']))
            df_fit = df_fit[~unlucky]
        else:
            do_fit = False
    
    df['devdex']		= np.log10(df[ycol]) - dm0fit(df[xcol])

    # ------------plot the parameter D0----------
    ax.plot(df[xcol], dm0fit(df[xcol]), 'k--')
    #im = ax.scatter(df[xcol], df[ycol], c=color, lw=0.5) # include this for color-coding by a given column
    ax.errorbar(df[xcol], np.log10(df[ycol]), df['e' + ycol]/(df[ycol]*np.log(10.0)), fmt='bo', markersize=5, lw=0.5, capsize=2, fillstyle='none', zorder=-5)
    if fit_robust: ax.errorbar(df_fit[xcol], np.log10(df_fit[ycol]), df_fit['e' + ycol]/(df_fit[ycol]*np.log(10.0)), fmt='bo', markersize=5, lw=0.5, capsize=2)
    if type(color) != str: plt.colorbar(im)

    mad = np.nanmedian(np.abs(df['devdex']))
    sigma		= np.nanstd(df['devdex'])
    ax = plt_dmpars_annotate(ax, xlabel, ylabel, ylim, yticks, popt, perr, sigma, coeff_label=['D', r'$\gamma$'], rval=spc1['corr_x_r'], pval=spc1['corr_x_p'])

    # ------------now fitting r0-------------
    if regres is not None:
        popt2,perr2 = fit_regres(df_fit, xcol, ycol2, regres=regres)
    else:
        popt2,pcov2	= np.polyfit(df_fit[xcol], np.log10(df_fit[ycol2]), 1, cov=True)
        perr2 		= np.sqrt(np.diag(pcov2))

    r0fit		= np.poly1d(popt2)
    
    df['devdex2']		= np.log10(df[ycol2]) - r0fit(df[xcol])

    # ------------plot the parameter r0----------
    ax2.plot(df[xcol], r0fit(df[xcol]), 'k--')
    #ax2.scatter(df[xcol], df[ycol2], c=color, lw=0.5) # include this for color-coding by a given column
    ax2.errorbar(df[xcol], np.log10(df[ycol2]), df['e' + ycol2]/(df[ycol2]*np.log(10.0)), fmt='bo', markersize=5, lw=0.5, capsize=2, fillstyle='none', zorder=-5)
    if fit_robust: ax2.errorbar(df_fit[xcol], np.log10(df_fit[ycol2]), df_fit['e' + ycol2]/(df_fit[ycol2]*np.log(10.0)), fmt='bo', markersize=5, lw=0.5, capsize=2)

    mad = np.nanmedian(np.abs(df['devdex2']))
    sigma		= np.nanstd(df['devdex2'])
    ax2 = plt_dmpars_annotate(ax2, xlabel, ylabel2, ylim2, yticks2, popt2, perr2, sigma, coeff_label=['R', r'$\eta$'], rval=spc2['corr_x_r'], pval=spc2['corr_x_p'])

    return popt, perr, popt2, perr2

#   ----------------------------------------------------------------------------------------------------------
def plot_3D_fit(x_data, y_data, z_data, popt, ylabel):
    # 1. Create the grid for the fit
    # Assuming x_data and y_data are your first two arrays
    x_range = np.linspace(x_data.min(), x_data.max(), 30)
    y_range = np.linspace(y_data.min(), y_data.max(), 30)
    X, Y = np.meshgrid(x_range, y_range)

    # 2. Evaluate your function on the grid
    # Replace 'your_fit_func' with your actual function
    Z_fit = linearxy(np.array([X, Y]), *popt)

    # 3. Setup the 3D plot
    fig = plt.figure(figsize=(10, 8))
    ax = fig.add_subplot(111, projection='3d')

    # 4. Plot raw data (scatter)
    ax.scatter(x_data, y_data, z_data, color='red', alpha=0.5, label='Data')

    # 5. Plot the fit (surface)
    # cmap and alpha are key to making it look "3D"
    surf = ax.plot_surface(X, Y, Z_fit, cmap='viridis', alpha=0.6, antialiased=True)

    ax.set_ylabel(r"log ($M_*/M_{\odot}$)")
    ax.set_xlabel(r"log (SFR/M_${\odot}$ yr$^{-1}$)")
    ax.set_zlabel(ylabel)
    plt.show(block=False)

    return ax

#	----------------------------------------------------------------------------------------------------------
def plt_dmpars_fit_multipar(df, xcol, x2col, ycol, ax, xlabel, ylabel, ylim, yticks, ycol2, ax2, ylabel2, ylim2, yticks2, yscale_log=True, fit_robust=True, outfilename=None, fortalk=False, scale_fit_thresh=10):
    
    df = df.sort_values(by=xcol)
    color = 'b' # df[x2col]

    # ------------plot SFMS--------------------
    if outfilename is not None:
        mass_col, sfr_col = 'medlsm', 'medsfr'
        fig = plt_sfms([df[mass_col].values, df_fit[mass_col].values], [df[sfr_col].values, df_fit[sfr_col].values], outfilename, fortalk=fortalk)

    # ------Fit DM0 or r0 vs log stellar mass------

    df_fit = df.copy()

    # ------------fit the param D0----------
    do_fit = True       
    while do_fit:
        lsmsfr_fit	= np.array([df_fit[xcol], df_fit[x2col]]) 
        popt,pcov	= curve_fit(linearxy, lsmsfr_fit, np.log10(df_fit[ycol]), p0=(0.25,0.0,2.16))
        perr 		= np.sqrt(np.diag(pcov))
        df_fit['devdex']		= np.log10(df_fit[ycol]) - linearxy(lsmsfr_fit, *popt)
        mad         = np.nanmedian(np.abs(df_fit['devdex']))

        df_fit['outlier_fl'] = np.abs(df_fit['devdex']) > scale_fit_thresh * mad # scale_fit_thresh is in globalpars.py
        
        if fit_robust and df_fit['outlier_fl'].any():
            unlucky = np.abs(df_fit['devdex']) == np.max(np.abs(df_fit['devdex']))
            df_fit = df_fit[~unlucky]
        else:
            do_fit = False
    
    lsmsfr	= np.array([df[xcol], df[x2col]]) 
    df['devdex']		= np.log10(df[ycol]) - linearxy(lsmsfr, *popt)
    
    # ------------plot the parameter D0----------
    ax.axhline(c='k',ls='--')
    im = ax.scatter(df[xcol], df['devdex'], c=color, lw=0.5)
    ax.errorbar(df[xcol], df['devdex'], df['e' + ycol] / (np.log(10.0) * df[ycol]), c='grey', fmt='o', markersize=5, lw=0.5, capsize=2, fillstyle='none', zorder=-5)
    if fit_robust: ax.errorbar(df_fit[xcol], df_fit['devdex'], df_fit['e' + ycol] / (np.log(10.0) * np.log10(df_fit[ycol])), fmt='bo', markersize=5, lw=0.5, capsize=2)
    if type(color) != str: plt.colorbar(im)

    mad_to_display = np.nanstd(df['devdex'])
    ax = plt_dmpars_annotate(ax, xlabel, ylabel, ylim, yticks, popt, perr, mad_to_display, yscale_log=yscale_log)

    ax_3d = plot_3D_fit(df_fit[xcol], df_fit[x2col], np.log10(df_fit[ycol]), popt, r"$\log D_0$")

    # ------------now fitting r0-------------
    popt2,pcov2	= curve_fit(linearxy, lsmsfr_fit, np.log10(df_fit[ycol2]), p0=(-0.5,0.0,1.0))
    perr2 		= np.sqrt(np.diag(pcov2))
    df_fit['devdex2']		= np.log10(df_fit[ycol2]) - linearxy(lsmsfr_fit, *popt2)
    df['devdex2']		= np.log10(df[ycol2]) - linearxy(lsmsfr, *popt2)

    # ------------plot the parameter r0----------
    ax2.axhline(c='k',ls='--')
    ax2.scatter(df[xcol], df['devdex2'], c=color, lw=0.5)
    ax2.errorbar(df[xcol], df['devdex2'], df['e' + ycol2] / (np.log(10.0) * df[ycol2]), c='grey', fmt='o', markersize=5, lw=0.5, capsize=2, fillstyle='none', zorder=-5)
    if fit_robust: ax2.errorbar(df_fit[xcol], df_fit['devdex2'], df_fit['e' + ycol2] / (np.log(10.0) * np.log10(df_fit[ycol2])), fmt='bo', markersize=5, lw=0.5, capsize=2)

    mad_to_display = np.nanstd(df['devdex2'])
    ax2 = plt_dmpars_annotate(ax2, xlabel, ylabel2, ylim2, yticks2, popt2, perr2, mad_to_display, yscale_log=yscale_log)

    ax2_3d = plot_3D_fit(df_fit[xcol], df_fit[x2col], np.log10(df_fit[ycol2]), popt2, r"$\log r_0$")

    return popt, perr, popt2, perr2

#	----------------------------------------------------------------------------------------------------------
def plt_dmpars(df, outfilename, fig_size, xcol='medlsm', y1col='D0', y2col='r0', x2col='medsfr', fit_robust=False, regres=None, fortalk=False, scale_fit_thresh=5):
	#	Plot LoSDM vs impact factor for a given inclination range
	
    fig 	= plt.figure(figsize=(2.4 * fig_size, fig_size))
    ax1	 	= fig.add_axes([0.08,0.15,0.42,0.83])
    ax2	    = fig.add_axes([0.57,0.15,0.42,0.83])

    df = df.dropna(subset=[xcol, y1col, y2col, x2col], axis=0)

    # ------printing (to screen) the full and partial Spearman Rank correlation coefficients and p-values------
    spearman_results1 = print_sr_corr(df, xcol, y1col, xcol2=x2col)
    spearman_results2 = print_sr_corr(df, xcol, y2col, xcol2=x2col)

    if 'lsm' in xcol: xlabel = r"log ($M_*/M_{\odot}$) - 10" 
    elif 'lgsm' in xcol: xlabel = r"log ($M_{\rm gas}/M_{\odot}$) - 10" 
    elif 'ssfr' in xcol: xlabel = r"log (sSFR/yr$^{-1}$)" 
    elif 'sfr' in xcol: xlabel = r"log (SFR/M$_{\odot}$ yr$^{-1}$)" 

    popt, perr, popt2, perr2 = plt_dmpars_fit_par(df, xcol, y1col, ax1, xlabel, r"log ($D_0 \:/ \:pc \: cm^{-3})$", [1.05, 2.7], None, 
                                  y2col, ax2, r"log ($r_0$ / kpc)", [1.25, 1.88], None,
                                  fit_robust=fit_robust, regres=regres, outfilename=None, fortalk=fortalk,scale_fit_thresh=scale_fit_thresh, spc1=spearman_results1, spc2=spearman_results2)
    
    # ------------save figure-------------
    figname = Path(outfilename + f"_xcol_{xcol}.pdf")
    save_fig(fig, figname.parent, figname.name, fortalk=fortalk)
    
    # --------------Multiparameter fit--------------------------------
    if 'medsfr_100Myr' in xcol:
        fig 	= plt.figure(figsize=(2.4 * fig_size, fig_size))
        ax1	 	= fig.add_axes([0.09,0.15,0.40,0.83])
        ax2	 	= fig.add_axes([0.59,0.15,0.40,0.83])

        popt_d0, perr_d0, popt_r0, perr_r0 = plt_dmpars_fit_multipar(df, xcol, x2col, y1col, ax1, xlabel, r"$\Delta \log D_0$", None, None, 
                                        y2col, ax2, r"$\Delta \log r_0$", None, None,
                                        yscale_log=False, fit_robust=fit_robust, outfilename=None, fortalk=fortalk, scale_fit_thresh=scale_fit_thresh)

        # ------------write fit params-------------
        fit_params_2D = np.array([popt_d0, perr_d0, popt_r0, perr_r0])
        fit_parms_1D = np.hstack([np.array([popt, perr, popt2, perr2]), np.atleast_2d(np.zeros(4)).transpose()])
        np.savetxt(f'{outfilename}_multifit_params.txt', np.vstack([fit_params_2D, fit_parms_1D]), fmt='%.2f    %.2f    %.2f')
        print(f'Saved figures {outfilename}_multifit_params.txt')

        # ------------save figure-------------
        figname = Path(outfilename + "_lsmsfr.pdf")
        save_fig(fig, figname.parent, figname.name, fortalk=fortalk)
    
    return (0)

#	----------------------------------------------------------------------------------------------------------