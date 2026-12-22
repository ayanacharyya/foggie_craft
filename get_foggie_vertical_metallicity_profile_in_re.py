#!/usr/bin/env python3

"""
    Title :      get_foggie_vertical_metallicity_profile_in_re
    Notes :      Bins the edge-on projected metallicity maps of FOGGIE snapshots (made by get_foggie_vertical_metallicity_profile.py) in conical bins along the minor and major axes,
                 in units of R/Re, using the same R/Re bins as the observed stacked analysis, so that FOGGIE can be compared to the observed stack
    Output :     Per-galaxy plots (png) and profiles (txt), plus a combined plot (png) and table (csv) of all galaxies
    Author :     Ayan Acharyya
    Started :    14-12-2026
    Examples :   run get_foggie_vertical_metallicity_profile_in_re.py --system ayan_local --halo 8508,2878
                 run get_foggie_vertical_metallicity_profile_in_re.py --system ayan_local --do_all_halos
                 run get_foggie_vertical_metallicity_profile_in_re.py --system ayan_ssd --do_all_halos --clobber
                 run get_foggie_vertical_metallicity_profile_in_re.py --system ayan_pleiades --foggie_dir /nobackupp19/aachary2/LowZRuns/ --do_all_halos --upto_kpc 5
"""
from craft_header import *
from craft_utils import *
setup_plot_style()
from foggie_header import *
from make_3D_FRB_electron_density import get_AM_vector
from get_foggie_metallicity_profile import get_halo_coords, my_foggie_load
from get_foggie_vertical_metallicity_profile import get_center_pix, bin_vertical_cones, bin_horizontal_cones, overplot_vertical_bin_mask, overplot_horizontal_bin_mask, overplot_binned_data, plot_projections_from_frb
start_time = datetime.now()

# ----------global variables------------
default_re_bin_edges = [0.0, 0.954, 1.909, 2.863, 3.817, 4.772, 5.726, 7.635] # R/Re bin edges of the observed stacked analysis (metallicity_bins_summary.csv); used only if the observed file is not found
re_columns = ['re_2d_stars_kpc', 're_3d_stars_kpc', 're_hi_table_kpc', 're_disk_rad_kpc', 're_2d_gas_map_kpc'] # all the Re estimates that are computed (if possible) for each galaxy
table_run = 'nref11c_nref9f' # the run that sfr_accretion_upto_disk.csv was made for; the table has no run column, so its values must not be used for the other (e.g. dwarf) runs of the same halo
disk_rad_to_re = 2.8 # disk radius (~R95 of stellar mass, from get_radius_mass()) divided by this gives Re of an exponential disk with the same extent, since R95 ~ 2.8 Re for an exponential disk

# --------------------------------------------------------------------------------------------------------
def read_obs_profile(obs_filename):
    '''
    Reads in the observed stacked metallicity profile (in R/Re bins), if the file exists
    Returns R/Re bin edges and the observed dataframe (None if the file does not exist)
    '''
    if os.path.exists(obs_filename):
        print(f'Reading observed binned profile from {obs_filename}')
        df_obs = pd.read_csv(obs_filename, comment='#')
        re_bin_edges = np.hstack([df_obs['r_start_Re'].values, df_obs['r_end_Re'].values[-1]])
        if not np.allclose(df_obs['r_start_Re'].values[1:], df_obs['r_end_Re'].values[:-1]):
            print(f'Warning: observed R/Re bins in {obs_filename} are not contiguous; using r_start_Re as bin edges')
        df_obs['r_mid_Re'] = (df_obs['r_start_Re'] + df_obs['r_end_Re']) / 2.
        obs_re_kpc = np.median(df_obs['r_end_kpc'] / df_obs['r_end_Re'])
        print(f'Observed stack uses Re = {obs_re_kpc:.2f} kpc')
    else:
        print(f'Observed file {obs_filename} not found, so using hard-coded default R/Re bins')
        df_obs = None
        re_bin_edges = np.array(default_re_bin_edges)

    return re_bin_edges, df_obs

# --------------------------------------------------------------------------------------------------------
def get_fits_list(args):
    '''
    Finds all the projected metallicity fits files (made by get_foggie_vertical_metallicity_profile.py) for the given halos
    If args.upto_kpc is provided, uses only those files, otherwise picks the largest available extent for each snapshot
    Returns pandas dataframe with one row per snapshot
    '''
    halos = ['*'] if args.do_all_halos else args.halo_arr
    files = []
    for halo in halos:
        files.extend(glob.glob(str(args.data_dir / f'{halo}_*_projected_met_map_upto*kpc.fits')))

    rows = []
    for file in sorted(files):
        match = re.match(r'(\d+)_(.+)_((?:DD|RD)\d{4})_projected_met_map_upto([\d.]+)kpc\.fits', Path(file).name)
        if match is None:
            print(f'Could not parse filename {file}, so skipping it')
            continue
        rows.append({'halo': match.group(1), 'run': match.group(2), 'output': match.group(3), 'upto_kpc': float(match.group(4)), 'fitsname': file})

    df = pd.DataFrame(rows, columns=['halo', 'run', 'output', 'upto_kpc', 'fitsname'])
    if args.upto_kpc is not None:
        df = df[np.isclose(df['upto_kpc'], args.upto_kpc)]
    else:
        df = df.sort_values('upto_kpc').drop_duplicates(subset=['halo', 'run', 'output'], keep='last') # largest available map, so as to reach the outermost Re bins

    print(f'Found {len(df)} snapshots with projected metallicity maps')
    return df.sort_values(['halo', 'output']).reset_index(drop=True)

# --------------------------------------------------------------------------------------------------------
def get_half_mass_radius(radius, mass):
    '''
    Computes the radius enclosing half of the total mass, given arrays of radii and masses (of particles or pixels)
    Returns half-mass radius, in the same units as radius
    '''
    good = np.isfinite(radius) & np.isfinite(mass) & (mass > 0)
    if not np.any(good): return np.nan
    order = np.argsort(radius[good])
    radius_sorted = radius[good][order]
    mass_cum = np.cumsum(mass[good][order])
    half_mass_radius = np.interp(0.5 * mass_cum[-1], mass_cum, radius_sorted)

    return half_mass_radius

# --------------------------------------------------------------------------------------------------------
def get_stellar_re_from_snap(args, sphere_rad_kpc=40., shell_width_kpc=1.):
    '''
    Loads the snapshot, determines the stellar disk radius and stellar mass with get_radius_mass() (from get_sfr_accretion.py),
    and then computes the stellar half-mass radius of all star particles within that disk radius, both in 3D and in 2D (face-on projected, using the same angular momentum vector as the projections)
    Returns dictionary of disk radius, log stellar mass, 3D and 2D stellar half mass radii (in kpc); NaNs if the snapshot is not available
    '''
    re_dict = {'disk_rad_kpc': np.nan, 'log_mstar': np.nan, 're_2d_stars_kpc': np.nan, 're_3d_stars_kpc': np.nan}

    # ----------reading in snapshot-----------
    halos_df_name = Path(args.code_path) / f'halo_infos/00{args.halo}/{args.run}/halo_c_v'
    snap_name = Path(args.foggie_dir) / f'halo_{int(args.halo):06d}' / args.run / args.output / args.output
    if not snap_name.exists() or not halos_df_name.exists():
        print(f'Snapshot {snap_name} (or {halos_df_name}) not found, so cannot compute stellar Re for {args.halo}:{args.output}')
        return re_dict

    from get_sfr_accretion import get_radius_mass # importing here, so that mpi4py is only needed when the snapshot needs to be read
    halo_center = get_halo_coords(halos_df_name, args.output)
    ds, refine_box = my_foggie_load(snap_name, halo_center)
    filter_particles(refine_box, filter_particle_types=['stars'])
    ds.add_field(('stars', 'radius_corrected'), function=radius_corrected_stars, units='kpc', take_log=False, force_override=True, sampling_type='particle')
    args.current_time = ds.current_time.in_units('Gyr').tolist()

    # ----------disk radius and stellar mass, same as in get_sfr_accretion.py-----------
    rho_cut = get_density_cut(args.current_time) # based on Cassi's CGM-ISM density cut-off
    sp = ds.sphere(ds.halo_center_kpc, (sphere_rad_kpc, 'kpc'))
    disk_rad_kpc, log_mstar = get_radius_mass(sp, args, rho_cut=rho_cut, shell_width_kpc=shell_width_kpc)

    # ----------stellar half mass radius within the disk radius-----------
    star_pos = np.column_stack([sp['stars', f'particle_position_{item}'].in_units('kpc').ndarray_view() for item in ['x', 'y', 'z']]) - ds.halo_center_kpc.in_units('kpc').ndarray_view()
    star_mass = sp['stars', 'particle_mass'].in_units('Msun').ndarray_view()
    norm_L = get_AM_vector(ds, radius_kpc=3., use_particles=False) # same as used for making the face-on and edge-on projections in get_foggie_vertical_metallicity_profile.py

    star_rad_3d = np.linalg.norm(star_pos, axis=1)
    star_rad_2d = np.sqrt(np.maximum(star_rad_3d ** 2 - (star_pos @ norm_L) ** 2, 0.)) # cylindrical radius in the disk plane, i.e. face-on projected radius
    in_disk = star_rad_3d <= disk_rad_kpc

    re_dict.update({'disk_rad_kpc': disk_rad_kpc, 'log_mstar': log_mstar,
                    're_2d_stars_kpc': get_half_mass_radius(star_rad_2d[in_disk], star_mass[in_disk]),
                    're_3d_stars_kpc': get_half_mass_radius(star_rad_3d[in_disk], star_mass[in_disk])})
    print(f'Stellar half-mass radius for {args.halo}:{args.output} within disk radius {disk_rad_kpc:.1f} kpc is {re_dict["re_2d_stars_kpc"]:.2f} kpc (2D face-on) and {re_dict["re_3d_stars_kpc"]:.2f} kpc (3D)')

    return re_dict

# --------------------------------------------------------------------------------------------------------
def get_re_from_gas_map(hdul):
    '''
    Computes the half-mass radius of the face-on projected gas surface density map, within the largest circle that fits inside the map
    This depends on the extent of the map, so is only a rough fallback
    Returns half-mass radius in kpc
    '''
    hdu = hdul['GAS DENSITY FACE ON PROJ']
    data, cdelt = hdu.data, hdu.header['CDELT1']
    yc, xc = get_center_pix(data)
    y, x = np.indices(data.shape)
    rad_kpc = np.sqrt((x - xc) ** 2 + (y - yc) ** 2) * cdelt
    within = rad_kpc <= (np.min(data.shape) / 2.) * cdelt

    return get_half_mass_radius(rad_kpc[within], data[within])

# --------------------------------------------------------------------------------------------------------
def get_re_from_table(args, table_filename):
    '''
    Reads in the (HI gas based) half-mass radius and the stellar disk radius from the table made by get_sfr_accretion.py, if available
    Returns HI half-mass radius and disk-radius based Re (= disk radius / disk_rad_to_re), both in kpc (NaN if unavailable)
    '''
    if not os.path.exists(table_filename):
        print(f'Table {table_filename} not found, so cannot get HI gas Re or disk radius based Re')
        return np.nan, np.nan
    if args.run != table_run:
        print(f'Table {os.path.basename(table_filename)} is only for the {table_run} runs, so cannot get HI gas Re or disk radius based Re from it for run {args.run}')
        return np.nan, np.nan
    df = pd.read_csv(table_filename, comment='#')
    df = df[(df['halo'].astype(str) == str(args.halo)) & (df['snap'] == args.output)]
    if len(df) == 0: return np.nan, np.nan

    re_hi = df['half_mass_rad'].iloc[-1] if df['half_mass_rad'].iloc[-1] > 0 else np.nan # -99 is used as dummy value in some tables
    re_disk = df['disk_rad'].iloc[-1] / disk_rad_to_re if df['disk_rad'].iloc[-1] > 0 else np.nan

    return re_hi, re_disk

# --------------------------------------------------------------------------------------------------------
def get_re_estimates(args, hdul, re_cache_filename, table_filename):
    '''
    Gets all available Re estimates for a given snapshot: stellar Re from the snapshot (cached in re_cache_filename, as it is expensive), HI gas Re from table, and gas Re from the face-on map
    Returns dictionary of Re estimates (in kpc) and related quantities
    '''
    # ----------reading cache, if available-----------
    if os.path.exists(re_cache_filename):
        df_cache = pd.read_csv(re_cache_filename, dtype={'halo': str})
        cached = df_cache[(df_cache['halo'] == args.halo) & (df_cache['run'] == args.run) & (df_cache['output'] == args.output)]
    else:
        df_cache = pd.DataFrame()
        cached = pd.DataFrame()

    if len(cached) > 0 and np.isfinite(cached['re_2d_stars_kpc'].iloc[-1]) and not args.clobber:
        print(f'Reading stellar Re for {args.halo}:{args.output} from {re_cache_filename}')
        re_dict = cached.iloc[-1][['disk_rad_kpc', 'log_mstar', 're_2d_stars_kpc', 're_3d_stars_kpc']].to_dict()
    else:
        re_dict = get_stellar_re_from_snap(args)

    re_hi_table_kpc, re_disk_rad_kpc = get_re_from_table(args, table_filename)
    if np.isfinite(re_dict['disk_rad_kpc']): re_disk_rad_kpc = re_dict['disk_rad_kpc'] / disk_rad_to_re # prefer the disk radius computed from the snapshot itself, if available
    re_dict.update({'halo': args.halo, 'run': args.run, 'output': args.output, 'redshift': args.current_redshift,
                    're_hi_table_kpc': re_hi_table_kpc, 're_disk_rad_kpc': re_disk_rad_kpc,
                    're_2d_gas_map_kpc': get_re_from_gas_map(hdul)})

    # ----------updating cache-----------
    columns = ['halo', 'run', 'output', 'redshift', 'disk_rad_kpc', 'log_mstar'] + re_columns
    df_cache = pd.concat([df_cache, pd.DataFrame([re_dict])[columns]], ignore_index=True)
    df_cache = df_cache.drop_duplicates(subset=['halo', 'run', 'output'], keep='last')
    df_cache.to_csv(re_cache_filename, index=False)

    return re_dict

# --------------------------------------------------------------------------------------------------------
def get_bin_coverage(data, center, opening_angle_deg, cone_mask, bin_edges):
    '''
    Computes the fraction of each conical bin (two cones) that lies within the map, by comparing the number of pixels in the bin with the expected area
    Returns array of covered fractions (1 = bin fully inside the map)
    '''
    yc, xc = center
    y, x = np.indices(data.shape)
    r = np.sqrt((x - xc) ** 2 + (y - yc) ** 2)
    npix_in_bin, _ = np.histogram(r[cone_mask], bins=bin_edges)
    npix_expected = np.radians(opening_angle_deg) * (bin_edges[1:] ** 2 - bin_edges[:-1] ** 2) # two cones, each of area (theta/2) * (r2^2 - r1^2)

    return npix_in_bin / npix_expected

# --------------------------------------------------------------------------------------------------------
def get_profile_in_re(data, cdelt, re_kpc, re_bin_edges, vertical_angle, horizontal_angle, solar_oh):
    '''
    Bins a given edge-on metallicity map (in Z/Zsun) in conical bins along the minor (vertical) and major (horizontal) axes, in the given R/Re bins
    Returns dataframe of binned profile, and the binned maps (in log Z/Zsun) along minor and major axes
    '''
    center_pix = get_center_pix(data)
    bin_edges_pix = re_bin_edges * re_kpc / cdelt

    _, vertical_means, vertical_cone_mask, vertical_binned_map = bin_vertical_cones(data, center_pix, vertical_angle, bin_edges_pix)
    _, horizontal_means, horizontal_cone_mask, horizontal_binned_map = bin_horizontal_cones(data, center_pix, horizontal_angle, bin_edges_pix)

    vertical_coverage = get_bin_coverage(data, center_pix, vertical_angle, vertical_cone_mask, bin_edges_pix)
    horizontal_coverage = get_bin_coverage(data, center_pix, horizontal_angle, horizontal_cone_mask, bin_edges_pix)

    df = pd.DataFrame({'r_start_Re': re_bin_edges[:-1], 'r_end_Re': re_bin_edges[1:], 'r_mid_Re': (re_bin_edges[:-1] + re_bin_edges[1:]) / 2.,
                       'r_start_kpc': re_bin_edges[:-1] * re_kpc, 'r_end_kpc': re_bin_edges[1:] * re_kpc,
                       'Z_minor': np.log10(vertical_means), 'Z_major': np.log10(horizontal_means), # log (Z/Zsun) of the mean Z/Zsun in each bin, same as in get_foggie_vertical_metallicity_profile.py
                       'coverage_minor': vertical_coverage, 'coverage_major': horizontal_coverage})
    df['OH_minor'] = df['Z_minor'] + solar_oh
    df['OH_major'] = df['Z_major'] + solar_oh
    half_width_kpc = np.min(data.shape) / 2. * cdelt
    df['complete_minor'] = df['r_end_kpc'] <= half_width_kpc # False if part of the bin lies outside the map; for narrow cones along the axes, the outer arc reaches the map edge first
    df['complete_major'] = df['r_end_kpc'] <= half_width_kpc # coverage_* columns are kept for information, but can deviate from 1 for small bins due to pixelisation

    return df, np.log10(vertical_binned_map), np.log10(horizontal_binned_map)

# --------------------------------------------------------------------------------------------------------
def plot_profile_in_re(df, ax, args, which='minor', color='k', label=None, df_obs=None, alpha=1, lw=1, markersize=5):
    '''
    Plots a given binned profile (in 12 + log(O/H)) vs R/Re; bins that are only partially covered by the map are shown with open symbols
    Returns axis handle
    '''
    complete = df[f'complete_{which}'].values
    ax.plot(df['r_mid_Re'], df[f'OH_{which}'], c=color, lw=lw, alpha=alpha, label=label)
    ax.scatter(df['r_mid_Re'][complete], df[f'OH_{which}'][complete], color=color, edgecolor='k', lw=0.5, s=markersize ** 2, alpha=alpha, zorder=10)
    ax.scatter(df['r_mid_Re'][~complete], df[f'OH_{which}'][~complete], facecolor='none', edgecolor=color, lw=1, s=markersize ** 2, alpha=alpha, zorder=10)

    return ax

# --------------------------------------------------------------------------------------------------------
def overplot_obs_profile(df_obs, ax, args, color='k', label='Observed stack (outflow)'):
    '''
    Overplots the observed stacked metallicity profile (in 12 + log(O/H)) vs R/Re
    Returns axis handle
    '''
    if df_obs is not None:
        ax.errorbar(df_obs['r_mid_Re'], df_obs['metallicity'], yerr=df_obs['metallicity_err'], c=color, ls='none', marker='s', markersize=4, capsize=2, lw=1, label=label, zorder=20)

    return ax

# --------------------------------------------------------------------------------------------------------
def plot_galaxy_in_re(data, minor_binned_map, major_binned_map, df_profile, re_kpc, half_width_kpc, re_bin_edges, vertical_angle, horizontal_angle, solar_oh, clim, args, df_obs=None):
    '''
    Makes a 3-panel figure (same layout as get_foggie_vertical_metallicity_profile.py) for one galaxy, but in R/Re units:
    edge-on metallicity map with the conical bins, binned map, and binned profiles along minor and major axes
    Returns figure handle
    '''
    fig, axes = plt.subplots(1, 3, figsize=(13, 4))
    fig.subplots_adjust(left=0.07, bottom=0.12, right=0.98, top=0.85, wspace=0.65) # top margin leaves room for the kpc axis label of the profile panel
    args.extent = np.array([-1, 1, -1, 1]) * half_width_kpc / re_kpc
    clabel = r'12 + log(O/H)'

    # ----------------making projection plots-------------------
    data_oh = data * 10 ** solar_oh # so that log10 of it is 12 + log(O/H)
    axes[0] = plot_projections_from_frb(data_oh, args, ax=axes[0], clim=clim, cmap='plasma', takelog=True, clabel=clabel, alpha=1, hide_cbar=False)
    axes[1] = plot_projections_from_frb(data_oh, args, ax=axes[1], clim=clim, cmap='plasma', takelog=True, clabel=clabel, alpha=0.4, hide_cbar=True)

    # ----------------overplotting bins-------------------
    axes[0] = overplot_vertical_bin_mask(0., 0., vertical_angle, re_bin_edges, axes[0])
    axes[0] = overplot_horizontal_bin_mask(0., 0., horizontal_angle, re_bin_edges, axes[0])
    axes[1] = overplot_binned_data(minor_binned_map + solar_oh, axes[1], args, clim=clim, clabel=clabel, cmap='plasma', horizontal_binned_map=major_binned_map + solar_oh)

    zoom_lim = np.min([args.extent[1], 1.1 * re_bin_edges[-1]]) # zoom in to just beyond the outermost bin, but not beyond the map
    for ax in axes[:2]:
        ax.set_xlim(-zoom_lim, zoom_lim)
        ax.set_ylim(-zoom_lim, zoom_lim)
        ax.set_xlabel(r'x / R$_e$', fontsize=args.fontsize)
        ax.set_ylabel(r'z / R$_e$', fontsize=args.fontsize)

    # ----------------making profile plots-------------------
    minor_color, major_color = 'cornflowerblue', 'salmon'
    axes[2] = plot_profile_in_re(df_profile, axes[2], args, which='minor', color=minor_color, label='Minor axis')
    axes[2] = plot_profile_in_re(df_profile, axes[2], args, which='major', color=major_color, label='Major axis')
    axes[2] = overplot_obs_profile(df_obs, axes[2], args, label='Observed (outflow)')
    axes[2] = annotate_axes(axes[2], r'R / R$_e$', clabel, args=args)
    axes[2].set_xlim(0, re_bin_edges[-1])
    axes[2].legend(fontsize=args.fontsize / args.fontfactor / 1.5, loc='best', frameon=False)

    ax_top = axes[2].secondary_xaxis('top', functions=(lambda x: x * re_kpc, lambda x: x / re_kpc))
    ax_top.set_xlabel('R (kpc)', fontsize=args.fontsize)
    ax_top.tick_params(axis='x', labelsize=args.fontsize)
    axes[2].tick_params(axis='x', which='both', top=False)

    fig.suptitle(f'{args.halo} {args.run} {args.output}, z = {args.current_redshift:.2f}, ' + r'R$_e$' + f' = {re_kpc:.2f} kpc', fontsize=args.fontsize)

    return fig

# --------------------------------------------------------------------------------------------------------
def plot_all_galaxies_in_re(df_all, re_bin_edges, args, df_obs=None, which='minor'):
    '''
    Plots binned profiles of all galaxies along a given axis (minor or major), with their median, and the observed stack overplotted
    Returns figure handle
    '''
    fig, ax = plt.subplots(figsize=(9, 4.5))
    fig.subplots_adjust(left=0.1, bottom=0.13, right=0.62, top=0.95) # leaving space on the right for the legend
    cmap = plt.get_cmap('tab10')

    for index, (gal, df_gal) in enumerate(df_all.groupby(['halo', 'run', 'output'], sort=False)):
        label = f'{gal[0]} {gal[2]} (z={df_gal["redshift"].iloc[0]:.1f}, ' + r'R$_e$' + f'={df_gal["re_kpc"].iloc[0]:.1f} kpc)'
        ax = plot_profile_in_re(df_gal, ax, args, which=which, color=cmap(index % 10), label=label, alpha=0.7, lw=0.7, markersize=4)

    # ----------median over galaxies, using only fully covered bins------------
    oh_complete = df_all[f'OH_{which}'].where(df_all[f'complete_{which}'])
    df_median = oh_complete.groupby(df_all['r_mid_Re']).median()
    ax.plot(df_median.index, df_median.values, c='k', lw=2, ls='--', label='FOGGIE median')

    ax = overplot_obs_profile(df_obs, ax, args, color='brown')
    ax = annotate_axes(ax, r'R / R$_e$', r'12 + log(O/H)', args=args)
    ax.set_xlim(0, re_bin_edges[-1])
    ax.text(0.03, 0.97, f'{which.capitalize()} axis', ha='left', va='top', transform=ax.transAxes, fontsize=args.fontsize)
    ax.legend(fontsize=args.fontsize / args.fontfactor / 1.5, loc='center left', bbox_to_anchor=(1.02, 0.5), frameon=False) # outside the axes, so that it does not hide the profiles

    return fig

# ---------------------main code-----------------------------
if __name__ == '__main__':
    args = parse_args()  # default simulation to work upon when comand line args not provided
    if not args.keep: plt.close('all')
    args.fontfactor = 1.
    craft_data_dir = Path(args.output_dir) / 'data' # where the mass, SFR tables live, i.e. before replacing CRAFT with sharing
    if not 'pleiades' in args.system: args.output_dir = args.output_dir.replace('CRAFT', 'sharing')

    # ----------inputs to change-------------------
    quant = 'metal'
    proj = 'EDGE ON'
    re_method = 're_disk_rad_kpc' # which Re to scale with; choose from re_columns, i.e. 're_disk_rad_kpc' (stellar disk radius from snapshot, or else from table, / disk_rad_to_re; available for all runs), 're_hi_table_kpc' (HI gas half-mass radius from table; only for nref11c_nref9f runs), 're_2d_stars_kpc' (face-on projected stellar half-mass radius; very compact in FOGGIE), 're_3d_stars_kpc' or 're_2d_gas_map_kpc' (rough, depends on map extent)
    solar_oh = 8.69 # 12 + log(O/H) for Z = Zsun, from Asplund et al. 2009, to convert log(Z/Zsun) to 12 + log(O/H)
    vertical_angle = 45 # total opening angle; same as get_foggie_vertical_metallicity_profile.py
    horizontal_angle = 20 # total opening angle; same as get_foggie_vertical_metallicity_profile.py

    # -----------determining directories----------------
    args.fig_dir = args.output_dir + 'metallicity_plots/'
    Path(args.fig_dir).mkdir(parents=True, exist_ok=True)

    args.data_dir = Path(args.output_dir) / 'metallicity_data'
    args.data_dir.mkdir(exist_ok=True, parents=True)

    obs_filename = args.data_dir / 'metallicity_bins_summary_from_Mariyam.csv' # observed stacked profile; read the R/Re bins from it
    re_cache_filename = args.data_dir / 'foggie_re_estimates.csv'
    table_filename = craft_data_dir / 'sfr_accretion_upto_disk.csv' # made by get_sfr_accretion.py; has HI gas half-mass radius and stellar disk radius
    re_text = '_inRe_' + re_method.replace('_kpc', '')

    # ---------------reading in observed bins----------------
    re_bin_edges, df_obs = read_obs_profile(obs_filename)

    # ---------------looping over snapshots----------------
    df_fits = get_fits_list(args)
    df_all = pd.DataFrame()

    for index, row in df_fits.iterrows():
        print(f'\nDoing snapshot ({index + 1}/{len(df_fits)}): {row["halo"]}:{row["run"]}:{row["output"]}, from {row["fitsname"]}..')
        args.halo, args.run, args.output = row['halo'], row['run'], row['output']
        args.upto_text = '_upto%.1Fkpc' % row['upto_kpc']

        # --------preparing data------------
        hdul = fits.open(row['fitsname'])
        hdu = hdul[f'GAS METALLICITY {proj} PROJ']
        data, cdelt = hdu.data, hdu.header['CDELT1']
        half_width_kpc = np.min(data.shape) / 2. * cdelt
        if 'REDSHIFT' in hdu.header:
            args.current_redshift = hdu.header['REDSHIFT']
        else:
            print(f'REDSHIFT keyword not found in header of {row["fitsname"]}, so assuming z = 1')
            args.current_redshift = 1.

        # --------getting Re------------
        re_dict = get_re_estimates(args, hdul, re_cache_filename, table_filename)
        re_kpc = re_dict[re_method]
        print(f'Re estimates for {args.halo}:{args.output}: ' + ', '.join([f'{item} = {re_dict[item]:.2f}' for item in re_columns]))
        if not np.isfinite(re_kpc):
            print(f'{re_method} not available for {args.halo}:{args.output}, so skipping this snapshot. Choose a different re_method, or run on a system where the snapshot is available.')
            continue
        if re_bin_edges[-1] * re_kpc > half_width_kpc:
            print(f'Warning: outermost bin ({re_bin_edges[-1] * re_kpc:.1f} kpc) extends beyond the map half-width ({half_width_kpc:.1f} kpc); outer bins will be partly or fully empty')

        # --------binning in Re------------
        df_profile, minor_binned_map, major_binned_map = get_profile_in_re(data, cdelt, re_kpc, re_bin_edges, vertical_angle, horizontal_angle, solar_oh)

        # ------------plotting and saving each galaxy--------------
        clim = [solar_oh - 1.7, solar_oh + 0.7] if 'nref' in args.run else None # same as get_foggie_vertical_metallicity_profile.py, but in 12 + log(O/H)
        fig = plot_galaxy_in_re(data, minor_binned_map, major_binned_map, df_profile, re_kpc, half_width_kpc, re_bin_edges, vertical_angle, horizontal_angle, solar_oh, clim, args, df_obs=df_obs)
        figname = f'{args.output}_{args.halo}_binned_{quant}{proj.replace(" ", "_").lower()}{re_text}{args.upto_text}.png'
        save_fig(fig, Path(args.fig_dir), figname, args)

        outfilename = args.data_dir / f'{args.output}_{args.halo}_binned_{quant}{proj.replace(" ", "_").lower()}{re_text}{args.upto_text}.txt'
        df_profile.to_csv(outfilename, sep='\t', index=False)
        print(f'Saved radial profile in R/Re in {outfilename}')

        df_profile.insert(0, 'halo', args.halo)
        df_profile.insert(1, 'run', args.run)
        df_profile.insert(2, 'output', args.output)
        df_profile.insert(3, 'redshift', args.current_redshift)
        df_profile.insert(4, 'log_mstar', re_dict['log_mstar'])
        df_profile.insert(5, 're_kpc', re_kpc)
        df_profile.insert(6, 're_method', re_method)
        df_all = pd.concat([df_all, df_profile], ignore_index=True)

    # ------------combined plot and table of all galaxies--------------
    if len(df_all) > 0:
        outfilename = args.data_dir / f'all_binned_{quant}{proj.replace(" ", "_").lower()}{re_text}.csv'
        df_all.to_csv(outfilename, index=False)
        print(f'\nSaved combined radial profiles of {df_all.groupby(["halo", "run", "output"]).ngroups} galaxies in R/Re in {outfilename}')

        for which in ['minor', 'major']:
            fig = plot_all_galaxies_in_re(df_all, re_bin_edges, args, df_obs=df_obs, which=which)
            figname = f'all_binned_{quant}{proj.replace(" ", "_").lower()}_{which}{re_text}.png'
            save_fig(fig, Path(args.fig_dir), figname, args)
    else:
        print(f'\nNo galaxy had {re_method} available, so no combined outputs were made')

    print('Completed in %s' % timedelta(seconds=(datetime.now() - start_time).seconds))
