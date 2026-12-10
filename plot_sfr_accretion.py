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

    #radius = df['diskrad']
    radius = df['half_mass_rad']
    
    df['sigma'] = df['sfr'] / (4 * np.pi * (radius)**2)
    df['log_sfr'] = np.log10(df['sfr'])
    df = df.rename(columns={'log_star_mass_from_snap': 'log_star_mass', 'log_gas_mass_from_profile': 'log_gas_mass'})
    df['log_ssfr'] = df['log_sfr'] - df['log_star_mass']

    return df

# ------------------------------------------------------------------------------------------------
def plot_sfra(df, args, xcol='log_star_mass', ycol='sfr', colorcol=None):
    '''
    Plot mass vs SFR in a single panel
    Saves plot
    Returns axis handle
    '''
    label_dict = {'log_star_mass': r'$\log$ [M$_*$/M$_{\odot}$]', 
                  'log_gas_mass': r'$\log$ [M$_{\rm gas}$/M$_{\odot}$]', 
                  'sfr': r'SFR [M$_{\odot}$ yr$^{-1}$]', 
                  'log_sfr': r'$\log$ [SFR/M$_{\odot}$ yr$^{-1}$]', 
                  'redshift': 'Redshift'}
    
    # --------------setting up figure---------
    fig, ax = plt.subplots(1, figsize=(3.6, 2.6))
    fig.subplots_adjust(left=0.12, bottom=0.13, right=0.98 if colorcol is None else 0.8, top=0.98)

    marker_arr = ['o', 's', '^', 'P', 'd', '*']
    color_arr = ['cornflowerblue', 'salmon', 'sienna', 'goldenrod', 'darkgreen', 'teal']
    df = df.sort_values(by=xcol)

    # popt = np.polyfit(df[xcol] - 10, df[ycol], 1)
    # print(popt)
    # ax.plot(df[xcol], np.poly1d(popt)(df[xcol].values - 10), c='k')

    # -------------plotting-------------
    for index, this_halo in enumerate(pd.unique(df['halo'])):
        df_sub = df[df['halo'] == this_halo]
        color = df_sub[colorcol] if colorcol is not None else 'cornflowerblue'
        p = ax.scatter(df_sub[xcol], df_sub[ycol], c=color, s=30, lw=1, ec='k', marker=marker_arr[index], alpha=0.8)
        #ax.plot(df_sub[xcol], df_sub[ycol], lw=0.5, c=color_arr[index])

    # ----------annotating and saving-----------
    ax.text(x=8.2, y=2.2, s=rf'{args.z_range[0]} $\leq z \less$ {args.z_range[1]}', ha='left', va='top', fontsize=args.fontsize / args.fontfactor)
    ax.text(x=8.2, y=2.0, s=f'#snapshots = {len(df)}', ha='left', va='top', fontsize=args.fontsize / args.fontfactor)
    ax = annotate_axes(ax, label_dict[xcol], label_dict[ycol], args=args, label='', clabel=label_dict[colorcol] if colorcol is not None else '', hide_cbar=colorcol is None, p=p, cticks_integer=True)
    ax.set_ylim(-2, 2.4)
    ax.set_xlim(7.7, 11.7)
    ax.set_xticks([8, 9, 10, 11])
    ax.set_yticks([-1, 0, 1, 2])

    # --------saving figure----------
    figname = f'{xcol}_vs_{ycol}_lsm_range_{args.lsm_range[0]}_{args.lsm_range[1]}_lsfr_range_{args.lsfr_range[0]}_{args.lsfr_range[1]}_zrange_{args.z_range[0]}_{args.z_range[1]}.png'
    save_fig(fig, args.plot_dir, figname, args=args, dpi=300)

    return ax

# -----main code-----------------
if __name__ == '__main__':
    args = parse_args()
    if not args.keep: plt.close('all')
    args.lsm_range = args.lsm_bins[0]

    # -----------------------read in snapshot list----------------------------------
    filename = args.output_dir / 'data' / 'sfr_accretion_upto_disk.csv'
    df_snap = pd.read_csv(filename)

    # -----------make plot--------------------
    ax = plot_sfra(df_snap, args, xcol='sigma_sfr', ycol='accr_rate_shell', colorcol='redshift')

    print('Completed in %s' % timedelta(seconds=(datetime.now() - start_time).seconds))
