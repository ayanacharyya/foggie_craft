#!/usr/bin/env python3

"""

    Title :      get_sfr_accretion
    Notes :      Derive stellar masses, disk size, SFRs and accretion rates for a list of FOGGIE snapshots
    Output :     Pandas dataframe
    Author :     Ayan Acharyya
    Started :    Dec 2026
    Examples :   run get_sfr_accretion.py --system ayan_pleiades --do_all_halos --do_all_sims
                 run get_sfr_accretion.py --system ayan_pleiades --halo 2878
                 run get_sfr_accretion.py --system ayan_local --do_all_halos
"""
from foggie_header import *
from craft_utils import annotate_axes, save_fig
from mpi4py import MPI
import gc

start_time = datetime.now()

# -----------------------------------------------------------------------------
def get_sfr_df(args):
    '''
    Reads in the dataframe that contains SFR of each snapshot of a given halo
    Returns pandas dataframe
    '''
    sfr_filename = args.code_path + 'halo_infos/00' + args.halo + '/' + args.run + '/sfr'
    if os.path.exists(sfr_filename):
        print_master(f'Reading SFR history from {sfr_filename}', args)
        sfr_df = pd.read_table(sfr_filename, names=('output', 'redshift', 'sfr'), comment='#', sep=r'\s+')
    else:
        print_master(f'Did not find {sfr_filename}, therefore will not include SFR', args)
        sfr_df = pd.DataFrame()

    return sfr_df

# -----------------------------------------------------------------------------
def get_mass_profile(args):
    '''
    Function to get the mass profile for a stars and gas, for a given output
    '''
    mass_filename = args.code_path + 'halo_infos/00' + args.halo + '/' + args.run + '/masses_z-less-2.hdf5'

    if os.path.exists(mass_filename):
        print_mpi(f'Reading in {mass_filename}', args)
        alldata = pd.read_hdf(mass_filename, key='all_data')
        thisdata = alldata[alldata['snapshot'] == args.output]

        if len(thisdata) == 0: # snapshot not found in masses less than z=2 file, so try greater than z=2 file
            mass_filename = mass_filename.replace('less', 'gtr')
            print_mpi(f'Could not find snapshot in previous file, now reading in {mass_filename}', args)
            alldata = pd.read_hdf(mass_filename, key='all_data')
            thisdata = alldata[alldata['snapshot'] == args.output]

            if len(thisdata) == 0: # snapshot still not found in file
                print_mpi('Snapshot not found in either file. Returning bogus mass', args)
                return np.nan

        mass_profile = thisdata[thisdata['radius'] <= args.diskrad]
        if len(mass_profile) == 0: # the smallest shell available in the mass profile is larger than the necessary radius within which we need the stellar mass
            print_mpi('Smallest shell avialable in mass profile is too large compared to args.diskrad. Returning nearest shell', args)
            return thisdata.head(1)
    else:
        print_mpi(f'File not found: {mass_filename}', args)
        return np.nan

    return mass_profile

# -----------------------------------------------------------------------------
def get_masses_and_re(args, get_re_using='gas_HI_mass'):
    '''
    Function to determine the stellar, gas, and halo (total) mass, for a given snapshot, which is defined as the mass contained within args.diskrad, which can either be a fixed absolute size in kpc OR = args.upto_re*Re
    Also determines the effective radius of stellar disk, based on the stellar mass profile
    Returns halo mass, gas mass, stellar mass, and stellar half-light radius
    '''

    mass_profile = get_mass_profile(args)

    if type(mass_profile) == pd.DataFrame:    
        mass_profile = mass_profile.sort_values('radius')

        mhalo = mass_profile['total_mass'].iloc[-1] # radius is in kpc, mass in Msun
        mgas = mass_profile['gas_mass'].iloc[-1] # radius is in kpc, mass in Msun
        mstar = mass_profile['stars_mass'].iloc[-1] # radius is in kpc, mass in Msun

        total_mass = mass_profile[get_re_using].iloc[-1]
        mask = mass_profile[get_re_using] <= total_mass/2
        if len(mass_profile[mask]) > 0:
            half_mass_radius = mass_profile[mask]['radius'].iloc[-1]
        else:
            print_mpi('Smallest shell avialable in mass profile is larger than half-mass. So returning the smallest shell as half-mass radius', args)
            half_mass_radius = mass_profile['radius'].iloc[0]
    else:
        mhalo, mgas, mstar, half_mass_radius = np.nan, np.nan, np.nan, np.nan

    return mhalo, mgas, mstar, half_mass_radius

# -----------------------------------------------------------------------------
def get_accretion_rates(refine_box, disk_rad_kpc, args, shell_width_kpc=1.0, delta_t_myr=5.3, exclude_ism=False, rho_cut=None):
    '''
    Computes the accretion rate of gas onto the disk (defined by spherical radius disk_rad_kpc)
    method='shell_flux'  : instantaneous radial mass flux across [disk_rad_kpc, disk_rad_kpc + shell_width_kpc]
    method='ballistic_dt': mass of infalling gas outside disk_rad_kpc that reaches disk_rad_kpc within delta_t_myr
    exclude_ism          : if True, excludes dense ISM clumps (density > rho_cut) from the infalling CGM gas
    Returns accretion rates for two different methods (in Msun/yr)
    '''
    rad = refine_box['gas', 'radius_corrected'].in_units('kpc').ndarray_view()
    vrad = refine_box['gas', 'radial_velocity'].in_units('kpc/yr').ndarray_view() # already relative to halo bulk_velocity
    mass = refine_box['gas', 'cell_mass'].in_units('Msun').ndarray_view()

    inflow_mask = (rad > disk_rad_kpc) & (vrad < 0)
    if exclude_ism and rho_cut is not None:
        rho = refine_box['gas', 'density'].in_units('g/cm**3').ndarray_view()
        inflow_mask = inflow_mask & (rho <= rho_cut)

    # ----method == 'shell_flux'-----
    shell_mask = inflow_mask & (rad <= disk_rad_kpc + shell_width_kpc)
    acc_rate_shell = np.sum(mass[shell_mask] * np.abs(vrad[shell_mask])) / shell_width_kpc
    
    # -----method == 'ballistic_dt'--------
    dt_yr = delta_t_myr * 1e6
    travel_dist_kpc = np.abs(vrad) * dt_yr
    ballistic_mask = inflow_mask & ((rad - disk_rad_kpc) <= travel_dist_kpc)
    acc_rate_ballistic = np.sum(mass[ballistic_mask]) / dt_yr

    print_mpi(f'Obtained accretion rates = {acc_rate_shell:.2f} Msun/yr from the shell method and {acc_rate_ballistic:.2f} Msun/yr from the ballistic method, for snap {args.halo}:{args.output}', args)

    return acc_rate_shell, acc_rate_ballistic

# -----------------------------------------------------------------------------
def get_radius_mass(box, args, rho_cut=None, shell_width_kpc=1.0):
    '''
    Computes the extent of stellar disk, by using a threshold of successive fractional increase in stellar mass in radial shells
    And the accretion rate of gas onto the disk
    Returns disk radius (in kpc), the cumulative stellar mass up to that shell (in log Msun), and accretion rate (in Msun/yr)
    '''
    field_dict = {'radius':('stars', 'radius_corrected'), 'mass':('stars', 'particle_mass')}
    unit_dict = {'radius':'kpc', 'mass':'Msun', 'stars_mass':'Msun', 'ystars_mass':'Msun', 'ystars_age':'Gyr'}

    # ------------getting the density cut-----------------
    if rho_cut is not None:
        box = box.cut_region(['obj["gas", "density"] > %.1E' % rho_cut])
        print('Imposing a density criteria to get ISM above density', rho_cut, 'g/cm^3')

    # ------------making mass profile-----------------
    df = pd.DataFrame()
    fields = ['radius', 'mass'] # only the relevant properties
    for index, field in enumerate(fields):
        print(f'Doing property ({index + 1}/{len(fields)}) {field}..')
        df[field] = box[field_dict[field]].in_units(unit_dict[field]).ndarray_view()
    
    df = df.sort_values(by='radius').reset_index(drop=True)

    # ----------binning mass profile--------------
    mass_increase_frac_thresh = 0.001 # fractional increase in stellar mass between successive radial shells, below which we will stop computing mass

    rad_bin_edges = np.arange(0, df['radius'].max() + shell_width_kpc, shell_width_kpc)
    mass_sums, edges, _ = binned_statistic(df['radius'], df['mass'], statistic='sum', bins=rad_bin_edges)
    mass_cum_sums = np.cumsum(mass_sums)
    mass_increase_frac = np.hstack([np.diff(mass_cum_sums), np.nan]) / mass_cum_sums

    valid_indices = np.where(mass_increase_frac <= mass_increase_frac_thresh)[0]
    index = valid_indices[0] if len(valid_indices) > 0 else len(mass_cum_sums) - 1
    disk_rad_kpc = edges[index + 1] # outer radius enclosing mass_cum_sums[index] (ensures >= 1 kpc)
    log_stellar_mass = np.log10(mass_cum_sums[index])

    print_mpi(f'Obtained log stellar mass = {log_stellar_mass:.2f} within radius {disk_rad_kpc:.1f} kpc, for snap {args.halo}:{args.output}', args)

    return disk_rad_kpc, log_stellar_mass

# -----main code-----------------
if __name__ == '__main__':
    args = parse_args()
    if not args.keep: plt.close('all')
    if args.system == "ayan_pleiades": args.code_dir = '/nobackupp19/aachary2/ayan_codes/foggie/foggie/'
    else: args.code_dir = '/Users/acharyya/Work/astro/ayan_codes/foggie/foggie/'
    
    # ---------initialising output dataframe-------------
    output_dfname = args.output_dir + 'data/sfr_accretion_upto_disk.csv'
    columns = ['halo', 'snap', 'redshift', 'sfr', 'disk_rad', 'log_star_mass_from_snap', 'log_star_mass_from_profile', 
               'log_gas_mass_from_profile', 'half_mass_rad', 'accr_rate_shell', 'accr_rate_ballistic']

    # ----------getting list of snapshots-----------
    if args.do_all_halos:
        halos = ['8508', '5036', '5016', '4123', '2392', '2878']
    else:
        halos = args.halo_arr

    if args.do_all_sims:
        list_of_sims = []
        for h in halos:
            args.halo = h
            list_of_sims.extend(get_all_sims_for_this_halo(args)) # all snapshots of this particular halo
    else:
        list_of_sims = list(itertools.product(halos, args.output_arr))
    total_snaps = len(list_of_sims)

    # --------domain decomposition; for mpi parallelisation-------------
    comm = MPI.COMM_WORLD
    ncores = comm.size
    rank = comm.rank
    print_master('Total number of MPI ranks = ' + str(ncores) + '. Starting at: {:%Y-%m-%d %H:%M:%S}'.format(datetime.now()), args)
    comm.Barrier() # wait till all cores reached here and then resume

    split_at_cpu = total_snaps - ncores * int(total_snaps/ncores)
    nper_cpu1 = int(total_snaps / ncores)
    nper_cpu2 = nper_cpu1 + 1
    if rank < split_at_cpu:
        core_start = rank * nper_cpu2
        core_end = (rank+1) * nper_cpu2 - 1
    else:
        core_start = split_at_cpu * nper_cpu2 + (rank - split_at_cpu) * nper_cpu1
        core_end = split_at_cpu * nper_cpu2 + (rank - split_at_cpu + 1) * nper_cpu1 - 1

    # -------------loop over snapshots-----------------
    rank_dfname = output_dfname.replace('.csv', f'_rank{rank}.csv') if ncores > 1 else output_dfname
    if os.path.exists(rank_dfname): os.remove(rank_dfname)

    print_mpi('Operating on snapshots ' + str(core_start + 1) + ' to ' + str(core_end + 1) + ', i.e., ' + str(core_end - core_start + 1) + ' out of ' + str(total_snaps) + ' snapshots', args)

    for index in range(core_start + args.start_index, core_end + 1):
        start_time_this_snapshot = datetime.now()
        this_sim = list_of_sims[index]
        args.halo = this_sim[0]
        args.output = this_sim[1]
        print_mpi('Doing snapshot ' + this_sim[1] + ' of halo ' + this_sim[0] + ' which is ' + str(index + 1 - core_start) + ' out of the total ' + str(core_end - core_start + 1) + ' snapshots...', args)

        sfr_df = get_sfr_df(args) # reading SFR df

        # -----------determining SFR and redshift--------------------
        if args.output in sfr_df['output'].values:
            sfr = sfr_df[sfr_df['output'] == args.output]['sfr'].values[0]
            args.current_redshift = sfr_df[sfr_df['output'] == args.output]['redshift'].values[0]
            
            try:
                # ---------------reading in the snapshot-----------------
                halos_df_name = args.code_path + f'halo_infos/00{args.halo}/{args.run}/halo_cen_smoothed'
                try:
                    ds, refine_box = load_sim(args, region='refine_box', do_filter_particles=True, disk_relative=False, halo_c_v_name=halos_df_name)
                except Exception as e:
                    print_mpi(f'Skipping {args.output} because {e}', args)
                
                args.current_time = refine_box.ds.current_time.in_units('Gyr').tolist()
                rho_cut = get_density_cut(args.current_time)  # based on Cassi's CGM-ISM density cut-off

                # ------determining extent for computing mass and accretion rate--------
                args.diskrad, log_mstar_from_snap = get_radius_mass(refine_box, args, rho_cut=rho_cut, shell_width_kpc=1.)
                acc_rate_shell, acc_rate_ballistic = get_accretion_rates(refine_box, args.diskrad, args, shell_width_kpc=1., exclude_ism=False, rho_cut=rho_cut)
                if np.isnan(log_mstar_from_snap):
                    raise ValueError('Failed to compute disk radius and stellar mass')

                # ------determining stellar mass--------                
                _, mgas, mstar, half_mass_radius = get_masses_and_re(args, get_re_using='gas_HI_mass')
                log_mstar_from_profile = np.log10(mstar)
                log_mgas_from_profile = np.log10(mgas)

                # ------appending to dataframe----------
                df_row = pd.DataFrame([[args.halo, args.output, args.current_redshift, sfr, args.diskrad, log_mstar_from_snap, log_mstar_from_profile, log_mgas_from_profile, half_mass_radius, acc_rate_shell, acc_rate_ballistic]], columns=columns)
                
                if 'ds' in locals(): del ds
                del refine_box
                gc.collect()

            except Exception as e:
                print_mpi(f'Snapshot {args.halo}:{args.output} failed due to {e}, therefore skipping, and not adding to dataframe', args)
                continue
            
        else:
            print_mpi(f'Snapshot {args.halo}:{args.output} is not in sfr_df, therefore skipping, and not adding to dataframe', args)
            continue

        # -----------saving dataframe---------------
        file_exists = os.path.exists(rank_dfname)
        df_row.to_csv(rank_dfname, index=False, mode='a' if file_exists else 'w', header=not file_exists)
        print_mpi(f'Completed snapshot {args.halo}:{args.output} in {timedelta(seconds=(datetime.now() - start_time_this_snapshot).seconds)}', args)
    
    # -----------merging per-rank dataframes on rank 0---------------
    comm.Barrier()
    if ncores > 1 and rank == 0:
        rank_dfs = []
        for r in range(ncores):
            r_file = output_dfname.replace('.csv', f'_rank{r}.csv')
            if os.path.exists(r_file):
                rank_dfs.append(pd.read_csv(r_file))
                os.remove(r_file)
        if len(rank_dfs) > 0:
            merged_df = pd.concat(rank_dfs, ignore_index=True)
            merged_df.to_csv(output_dfname, index=False)

    print_master(f'Saved dataframe as {output_dfname}', args)

    if ncores > 1: print_master('Parallely: time taken for ' + str(total_snaps) + ' snapshots with ' + str(ncores) + ' cores was %s' % timedelta(seconds=(datetime.now() - start_time).seconds), args)
    else: print_master('Serially: time taken for ' + str(total_snaps) + ' snapshots with ' + str(ncores) + ' core was %s' % timedelta(seconds=(datetime.now() - start_time).seconds), args)