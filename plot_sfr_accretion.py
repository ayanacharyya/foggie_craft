#!/usr/bin/env python3
"""
    Title :      plot_sfr_accretion.py
    Notes :      Make accretion rate vs SFR of FOGGIE snapshots
    Output :     Plots as PDF
    Author :     Ayan Acharyya
    Started :    Dec 2026
    Examples :   run plot_sfr_accretion.py
"""
from craft_header import *
from craft_utils import *
setup_plot_style()

start_time = datetime.now()

# ------------------------------------------------------------------------------------------------
def read_snap_list(args, filename='sfr_accretion_upto_disk.csv', filepath=None):
    '''
    Reads in the list of FOGGIE simulation snapshots from <filename>
    Returns pandas dataframe
    '''
    if filepath is None:
        filepath =	args.data_dir / filename
    df = pd.read_csv(filepath, comment='#')
    df = df.drop_duplicates(subset=['halo', 'snap'], keep='last')

    #radius = df['diskrad'] # in kpc
    radius = df['half_mass_rad'] # in kpc
    
    df['sigma_sfr'] = df['sfr'] / (4 * np.pi * (radius)**2) # now in msun/yr/kpc^2
    df['sigma_accr_rate_shell'] = df['accr_rate_shell'] / (4 * np.pi * (radius)**2)
    df['sigma_accr_rate_ballistic'] = df['accr_rate_ballistic'] / (4 * np.pi * (radius)**2)

    df['log_sfr'] = np.log10(df['sfr'])
    df = df.rename(columns={'log_star_mass_from_snap': 'log_star_mass', 'log_gas_mass_from_profile': 'log_gas_mass'})
    df['log_ssfr'] = df['log_sfr'] - df['log_star_mass']

    return df

# ------------------------------------------------------------------------------------------------
def fit_accretion_powerlaw_log(sigma_sfr, sigma_accr, sigma_0=10.0):
    """
    Fits log10(sigma_accr / sigma_0) = log10(a0) + gamma * log10(sigma_sfr / sigma_0).
    Make sure sigma_sfr and sigma_accr are in the same units as sigma_0.
    """
    # Keep only positive values for log-space fitting
    mask = (sigma_sfr > 0) & (sigma_accr > 0) & np.isfinite(sigma_sfr) & np.isfinite(sigma_accr)
    
    x = np.log10(sigma_sfr[mask] / sigma_0)
    y = np.log10(sigma_accr[mask] / sigma_0)
    
    res = linregress(x, y)
    
    gamma = res.slope
    gamma_err = res.stderr
    
    a0 = 10.0 ** res.intercept
    a0_err = a0 * np.log(10.0) * res.intercept_stderr  # standard error propagation
    
    return {
        "a0": a0,
        "a0_err": a0_err,
        "gamma": gamma,
        "gamma_err": gamma_err,
        "r_value": res.rvalue,
    }

# ------------------------------------------------------------------------------------------------
def plot_sfra(df_master, args, xcol='sigma_sfr', ycol='sigma_accr_rate_shell', colorcol=None):
    '''
    Plot mass vs SFR in a single panel
    Saves plot
    Returns axis handle
    '''
    label_dict = {'log_star_mass': r'$\log$ [M$_*$/M$_{\odot}$]', 
                  'log_gas_mass': r'$\log$ [M$_{\rm gas}$/M$_{\odot}$]', 
                  'sfr': r'SFR [M$_{\odot}$ yr$^{-1}$]', 
                  'log_sfr': r'$\log$ [SFR/M$_{\odot}$ yr$^{-1}$]', 
                  'redshift': 'Redshift',
                  'sigma_sfr': r'$\Sigma_{\rm SFR}$ [M$_{\odot}$ yr$^{-1}$ kpc$^{-2}$]', 
                  'sigma_accr_rate_shell': r'$\Sigma_{\rm acc, shell}$ [M$_{\odot}$ yr$^{-1}$ kpc$^{-2}$]', 
                  'sigma_accr_rate_ballistic': r'$\Sigma_{\rm acc, ballistic}$ [M$_{\odot}$ yr$^{-1}$ kpc$^{-2}$]', 
                  }
    log_mass_bins = np.arange(9.0, 11.5 + 0.5, 0.5)

    # --------------setting up figure---------
    fig, axes = plt.subplots(1, len(log_mass_bins) - 1, figsize=(14, 4))
    fig.subplots_adjust(left=0.07, bottom=0.13, right=0.98 if colorcol is None else 0.95, top=0.98)

    marker_arr = ['o', 's', '^', 'P', 'd', '*']
    color_arr = ['cornflowerblue', 'salmon', 'sienna', 'goldenrod', 'darkgreen', 'teal']
    df_master = df_master.sort_values(by=xcol)

    # -------------plotting-------------
    for index1, ax in enumerate(axes):
        log_mass_min = log_mass_bins[index1]
        log_mass_max = log_mass_bins[index1 + 1]
        df = df_master[df_master['log_star_mass'].between(log_mass_min, log_mass_max)]
        
        if len(df) > 0:
            # ------looping over halos-----------
            for index, this_halo in enumerate(pd.unique(df['halo'])):
                df_sub = df[df['halo'] == this_halo]
                color = df_sub[colorcol] if colorcol is not None else color_arr[index]
                p = ax.scatter(df_sub[xcol], df_sub[ycol], c=color, s=70, lw=0.5, ec='k', marker=marker_arr[index], alpha=0.6, 
                               vmin=0 if colorcol == 'redshift' else None, vmax= 6 if colorcol == 'redshift' else None)

            # -------------fitting-------------
            params = fit_accretion_powerlaw_log(df[xcol].values, df[ycol].values, sigma_0=sigma_sfr0)

            x_grid = np.logspace(np.log10(df[xcol].min()), np.log10(df[xcol].max()), 20)
            y_fit_quant = ufloat(params['a0'], params['a0_err']) * sigma_sfr0 * ((x_grid / sigma_sfr0) ** ufloat(params['gamma'], params['gamma_err']))

            y_fit = unp.nominal_values(y_fit_quant)
            y_low = y_fit - unp.std_devs(y_fit_quant)
            y_high = y_fit + unp.std_devs(y_fit_quant)

            ax.plot(x_grid, y_fit, color='crimson', lw=1, ls="--")
            ax.fill_between(x_grid, y_low, y_high, color='salmon', alpha=0.2, lw=0)

            label = r'$\log$ [M$_*$/M$_{\odot}$] $\in$' + f'[{log_mass_min}, {log_mass_max}]\n' + rf"Fit: $a_0={params['a0']:.2f}\pm{params['a0_err']:.2f}$," + f'\n' + rf"$\gamma={params['gamma']:.2f}\pm{params['gamma_err']:.2f}$"
            ax.text(0.05, 0.05, label, ha='left', va='bottom', fontsize=args.fontsize / args.fontfactor, transform=ax.transAxes)

        # ----------annotating and saving-----------
        ax = annotate_axes(ax, label_dict[xcol], label_dict[ycol], args=args, 
                           label= f'{len(pd.unique(df["halo"]))} halos\n{len(df)} snapshots', yloc=0.95,
                           clabel='' if colorcol is None or index1 < len(axes) - 1 else label_dict[colorcol], hide_cbar=colorcol is None or index1 < len(axes) - 1, p=p, cticks_integer=True,
                           hide_xaxis=False, hide_yaxis=index1 > 0,
                           )

        ax.set_xlim(1e-3, 3)
        ax.set_ylim(1e-3, 3)

        ax.set_yscale('log')
        ax.set_xscale('log')

    # --------saving figure----------
    colortext = f'_colorby_{colorcol}' if colorcol is not None else ''
    figname = f'{xcol}_vs_{ycol}{colortext}.png'
    save_fig(fig, args.plot_dir, figname, args=args, dpi=300)

    return ax

# -----main code-----------------
if __name__ == '__main__':
    args = parse_args()
    if not args.keep: plt.close('all')
    args.fontsize = 12
    args.fontfactor = 1.2
    sigma_sfr0 = 1 #Msun/yr/kpc^2
    '''
    # -----------------------merging snapshot lists----------------------------------
    filenames = str(args.data_dir / 'sfr_accretion_upto_disk_rank*.csv')
    files = glob.glob(filenames)
    dfs = []
    for file in files:
        dfs.append(pd.read_csv(file))
    df_merged = pd.concat(dfs, ignore_index=True)
    df_merged.to_csv(filenames.replace('_rank*', ''), index=False)
    '''
    # -----------------------read in snapshot list----------------------------------
    #filename = args.data_dir / 'sfr_accretion_upto_disk.csv'
    filename = args.data_dir / 'sfr_accretion_upto_disk_partial.csv'
    df = read_snap_list(args, filename=filename)

    # -----------make plot--------------------
    ax = plot_sfra(df, args, xcol='sigma_sfr', ycol='sigma_accr_rate_shell', colorcol='redshift')
    #ax = plot_sfra(df, args, xcol='sigma_sfr', ycol='sigma_accr_rate_ballistic', colorcol='log_star_mass')

    print('Completed in %s' % timedelta(seconds=(datetime.now() - start_time).seconds))
