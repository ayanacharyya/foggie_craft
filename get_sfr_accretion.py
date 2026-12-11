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
from mpi4py import MPI
import gc
import socket

start_time = datetime.now()
HOSTNAME = socket.gethostname()
SFR_CACHE = {}
MASS_CACHE = {}


# -----------------------------------------------------------------------------
def print_mpi(string, args):
    '''
    Override print_mpi locally to avoid subprocess fork() memory overhead on Pleiades
    '''
    comm = MPI.COMM_WORLD
    myprint_orig(f'[{comm.rank}] {{{HOSTNAME}}} {string}\n', args)

# -----------------------------------------------------------------------------
def get_rss_gb():
    try:
        with open('/proc/self/status') as f:
            for line in f:
                if line.startswith('VmRSS:'):
                    return int(line.split()[1]) / (1024.0 * 1024.0)
    except Exception:
        pass
    return -1.0

# -----------------------------------------------------------------------------
def merge_and_load_existing(output_dfname, args):
    '''
    Merges any existing output_dfname and leftover _rank*.csv files on rank 0,
    saves the deduplicated checkpoint to output_dfname, and returns completed (halo, snap) pairs.
    '''
    rank_files = sorted(glob.glob(output_dfname.replace('.csv', '_rank*.csv')))
    dfs = []
    if os.path.exists(output_dfname):
        try:
            dfs.append(pd.read_csv(output_dfname, dtype={'halo': str, 'snap': str}))
        except Exception as e:
            print_mpi(f'Warning: could not read {output_dfname}: {e}', args)

    for rf in rank_files:
        try:
            dfs.append(pd.read_csv(rf, dtype={'halo': str, 'snap': str}))
        except Exception as e:
            print_mpi(f'Warning: could not read {rf}: {e}', args)

    if len(dfs) == 0:
        return set()

    merged_df = pd.concat(dfs, ignore_index=True)
    merged_df['halo'] = merged_df['halo'].astype(str).str.zfill(4)
    merged_df['snap'] = merged_df['snap'].astype(str)
    merged_df = merged_df.drop_duplicates(subset=['halo', 'snap'], keep='last').reset_index(drop=True)
    merged_df.to_csv(output_dfname, index=False)

    for rf in rank_files:
        if os.path.exists(rf):
            os.remove(rf)

    print_mpi(f'Merged checkpoint into {output_dfname} ({len(merged_df)} completed snapshots)', args)
    return set(zip(merged_df['halo'], merged_df['snap']))

# -----------------------------------------------------------------------------
def get_sfr_df(args):
    '''
    Reads in the dataframe that contains SFR of each snapshot of a given halo (cached per halo)
    Returns pandas dataframe
    '''
    cache_key = (args.halo, args.run)
    if cache_key in SFR_CACHE:
        return SFR_CACHE[cache_key]

    sfr_filename = args.code_path + 'halo_infos/00' + args.halo + '/' + args.run + '/sfr'
    if os.path.exists(sfr_filename):
        print_mpi(f'Reading SFR history from {sfr_filename}', args)
        sfr_df = pd.read_table(sfr_filename, names=('output', 'redshift', 'sfr'), comment='#', sep=r'\s+')
    else:
        print_mpi(f'Did not find {sfr_filename}, therefore will not include SFR', args)
        sfr_df = pd.DataFrame()

    SFR_CACHE[cache_key] = sfr_df
    return sfr_df

# -----------------------------------------------------------------------------
def _load_mass_hdf5(mass_filename, args):
    if mass_filename in MASS_CACHE:
        return MASS_CACHE[mass_filename]
    if len(MASS_CACHE) >= 2:
        MASS_CACHE.clear()
        gc.collect()
    if os.path.exists(mass_filename):
        print_mpi(f'Reading in {mass_filename}', args)
        MASS_CACHE[mass_filename] = pd.read_hdf(mass_filename, key='all_data')
    else:
        print_mpi(f'File not found: {mass_filename}', args)
        MASS_CACHE[mass_filename] = None
    return MASS_CACHE[mass_filename]

# -----------------------------------------------------------------------------
def get_mass_profile(args):
    '''
    Function to get the mass profile for stars and gas, for a given output
    '''
    base_filename = args.code_path + 'halo_infos/00' + args.halo + '/' + args.run + '/masses_z-less-2.hdf5'
    alldata = _load_mass_hdf5(base_filename, args)

    thisdata = alldata[alldata['snapshot'] == args.output] if alldata is not None else pd.DataFrame()

    if len(thisdata) == 0: # snapshot not found in masses less than z=2 file, so try greater than z=2 file
        gtr_filename = base_filename.replace('less', 'gtr')
        alldata_gtr = _load_mass_hdf5(gtr_filename, args)
        if alldata_gtr is not None:
            thisdata = alldata_gtr[alldata_gtr['snapshot'] == args.output]

    if len(thisdata) == 0:
        print_mpi('Snapshot not found in mass profile files. Returning bogus mass', args)
        return np.nan

    mass_profile = thisdata[thisdata['radius'] <= args.diskrad]
    if len(mass_profile) == 0: # the smallest shell available in the mass profile is larger than the necessary radius within which we need the stellar mass
        print_mpi('Smallest shell available in mass profile is too large compared to args.diskrad. Returning nearest shell', args)
        return thisdata.head(1)

    return mass_profile

# -----------------------------------------------------------------------------
def get_masses_and_re(args, get_re_using='gas_HI_mass'):
    '''
    Function to determine the stellar, gas, and halo (total) mass, for a given snapshot, which is defined as the mass contained within args.diskrad
    Also determines the effective radius of stellar disk, based on the mass profile
    Returns halo mass, gas mass, stellar mass, and half-mass radius
    '''
    mass_profile = get_mass_profile(args)

    if isinstance(mass_profile, pd.DataFrame):
        mass_profile = mass_profile.sort_values('radius')

        mhalo = mass_profile['total_mass'].iloc[-1] # radius is in kpc, mass in Msun
        mgas = mass_profile['gas_mass'].iloc[-1] # radius is in kpc, mass in Msun
        mstar = mass_profile['stars_mass'].iloc[-1] # radius is in kpc, mass in Msun

        total_mass = mass_profile[get_re_using].iloc[-1]
        mask = mass_profile[get_re_using] <= total_mass / 2
        if len(mass_profile[mask]) > 0:
            half_mass_radius = mass_profile[mask]['radius'].iloc[-1]
        else:
            print_mpi('Smallest shell available in mass profile is larger than half-mass. So returning the smallest shell as half-mass radius', args)
            half_mass_radius = mass_profile['radius'].iloc[0]
    else:
        mhalo, mgas, mstar, half_mass_radius = np.nan, np.nan, np.nan, np.nan

    return mhalo, mgas, mstar, half_mass_radius

# -----------------------------------------------------------------------------
def get_accretion_rates(region, disk_rad_kpc, args, shell_width_kpc=1.0, delta_t_myr=5.3, exclude_ism=False, rho_cut=None):
    '''
    Computes the accretion rate of gas onto the disk (defined by spherical radius disk_rad_kpc)
    method='shell_flux'  : instantaneous radial mass flux across [disk_rad_kpc, disk_rad_kpc + shell_width_kpc]
    method='ballistic_dt': mass of infalling gas outside disk_rad_kpc that reaches disk_rad_kpc within delta_t_myr
    exclude_ism          : if True, excludes dense ISM clumps (density > rho_cut) from the infalling CGM gas
    Returns accretion rates for two different methods (in Msun/yr)
    '''
    rad = region['gas', 'radius_corrected'].in_units('kpc').ndarray_view()
    vrad = region['gas', 'radial_velocity'].in_units('kpc/yr').ndarray_view() # already relative to halo bulk_velocity
    mass = region['gas', 'cell_mass'].in_units('Msun').ndarray_view()

    inflow_mask = (rad > disk_rad_kpc) & (vrad < 0)
    if exclude_ism and rho_cut is not None:
        rho = region['gas', 'density'].in_units('g/cm**3').ndarray_view()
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
def get_radius_mass(region, args, rho_cut=None, shell_width_kpc=1.0):
    '''
    Computes the extent of stellar disk (within ISM gas density cut rho_cut), by using a threshold of successive fractional increase in stellar mass in radial shells
    Returns disk radius (in kpc) and the cumulative stellar mass up to that shell (in log Msun)
    '''
    # ------------getting the density cut-----------------
    if rho_cut is not None:
        box = region.cut_region(['obj["gas", "density"] > %.1E' % rho_cut])
        print_mpi(f'Imposing a density criteria to get ISM above density {rho_cut:.1E} g/cm^3', args)
    else:
        box = region

    star_rad = box['stars', 'radius_corrected'].in_units('kpc').ndarray_view()
    star_mass = box['stars', 'particle_mass'].in_units('Msun').ndarray_view()

    if len(star_rad) == 0:
        return np.nan, np.nan

    # ----------binning mass profile--------------
    mass_increase_frac_thresh = 0.001 # fractional increase in stellar mass between successive radial shells, below which we will stop computing mass

    rad_bin_edges = np.arange(0, star_rad.max() + shell_width_kpc, shell_width_kpc)
    mass_sums, edges, _ = binned_statistic(star_rad, star_mass, statistic='sum', bins=rad_bin_edges)
    mass_cum_sums = np.cumsum(mass_sums)
    mass_increase_frac = np.hstack([np.diff(mass_cum_sums), np.nan]) / np.maximum(mass_cum_sums, 1e-10)

    valid_indices = np.where(mass_increase_frac <= mass_increase_frac_thresh)[0]
    index = valid_indices[0] if len(valid_indices) > 0 else len(mass_cum_sums) - 1
    disk_rad_kpc = edges[index + 1] # outer radius enclosing mass_cum_sums[index] (ensures >= 1 kpc)
    log_stellar_mass = np.log10(mass_cum_sums[index]) if mass_cum_sums[index] > 0 else np.nan

    print_mpi(f'Obtained log stellar mass = {log_stellar_mass:.2f} within radius {disk_rad_kpc:.1f} kpc, for snap {args.halo}:{args.output}', args)

    return disk_rad_kpc, log_stellar_mass

# -----------------------------------------------------------------------------
def _process_snapshot_in_child(args):
    '''
    Runs yt snapshot loading and measurements inside an isolated forked child process.
    If yt/HDF5 hits a C-level SIGSEGV on a bad snapshot, only this child dies instead of mpiexec.
    '''
    read_fd, write_fd = os.pipe()
    sys.stdout.flush()
    sys.stderr.flush()

    pid = os.fork()
    if pid == 0:
        os.close(read_fd)
        try:
            halos_df_name = args.code_path + f'halo_infos/00{args.halo}/{args.run}/halo_cen_smoothed'
            ds, refine_box = load_sim(args, region='refine_box', do_filter_particles=True, disk_relative=False, halo_c_v_name=halos_df_name)

            args.current_time = ds.current_time.in_units('Gyr').tolist()
            rho_cut = get_density_cut(args.current_time) # based on Cassi's CGM-ISM density cut-off

            sphere_rad_kpc = 40.0
            center = getattr(ds, 'halo_center_kpc', refine_box.center)
            sp = ds.sphere(center, (sphere_rad_kpc, 'kpc'))
            sp.set_field_parameter('bulk_velocity', refine_box.get_field_parameter('bulk_velocity'))

            diskrad, log_mstar_from_snap = get_radius_mass(sp, args, rho_cut=rho_cut, shell_width_kpc=1.)
            if np.isnan(log_mstar_from_snap):
                raise ValueError('Failed to compute disk radius and stellar mass')

            target_region = refine_box if diskrad >= (sphere_rad_kpc - 5.0) else sp
            if target_region is refine_box:
                diskrad, log_mstar_from_snap = get_radius_mass(refine_box, args, rho_cut=rho_cut, shell_width_kpc=1.)

            acc_rate_shell, acc_rate_ballistic = get_accretion_rates(target_region, diskrad, args, shell_width_kpc=1., exclude_ism=False, rho_cut=rho_cut)

            payload = pkl.dumps(('ok', (float(diskrad), float(log_mstar_from_snap), float(acc_rate_shell), float(acc_rate_ballistic))))
        except Exception as e:
            payload = pkl.dumps(('err', str(e)))

        try:
            os.write(write_fd, payload)
        finally:
            os.close(write_fd)
            sys.stdout.flush()
            sys.stderr.flush()
            os._exit(0)
    else:
        os.close(write_fd)
        chunks = []
        while True:
            chunk = os.read(read_fd, 65536)
            if not chunk:
                break
            chunks.append(chunk)
        os.close(read_fd)
        _, status = os.waitpid(pid, 0)

        if os.WIFSIGNALED(status):
            sig = os.WTERMSIG(status)
            raise RuntimeError(f'Child worker killed by C-level signal {sig} (possible corrupt HDF5/yt snapshot)')
        if os.WIFEXITED(status) and os.WEXITSTATUS(status) != 0:
            raise RuntimeError(f'Child worker exited with non-zero status {os.WEXITSTATUS(status)}')
        if len(chunks) == 0:
            raise RuntimeError('Child worker returned empty payload')

        tag, data = pkl.loads(b''.join(chunks))
        if tag == 'err':
            raise RuntimeError(data)
        return data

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

    # --------MPI setup & checkpoint resume-------------
    comm = MPI.COMM_WORLD
    ncores = comm.size
    rank = comm.rank
    print_master('Total number of MPI ranks = ' + str(ncores) + '. Starting at: {:%Y-%m-%d %H:%M:%S}'.format(datetime.now()), args)

    completed_snaps = merge_and_load_existing(output_dfname, args) if rank == 0 else set()
    completed_snaps = comm.bcast(completed_snaps, root=0)
    comm.Barrier()

    list_of_sims = [(str(h).zfill(4), str(s)) for (h, s) in list_of_sims if (str(h).zfill(4), str(s)) not in completed_snaps]
    random.Random(42).shuffle(list_of_sims)
    total_snaps = len(list_of_sims)

    my_sims = list_of_sims[rank::ncores]
    my_sims = my_sims[args.start_index:]

    # -------------loop over snapshots-----------------
    rank_dfname = output_dfname.replace('.csv', f'_rank{rank}.csv')

    print_mpi(f'Operating on {len(my_sims)} remaining snapshots out of {total_snaps} total remaining', args)

    for idx, this_sim in enumerate(my_sims):
        start_time_this_snapshot = datetime.now()
        args.halo = this_sim[0]
        args.output = this_sim[1]
        print_mpi(f'Doing snapshot {this_sim[1]} of halo {this_sim[0]} ({idx + 1}/{len(my_sims)}) [Parent RSS: {get_rss_gb():.2f} GB]...', args)

        sfr_df = get_sfr_df(args) # reading SFR df

        # -----------determining SFR and redshift--------------------
        if len(sfr_df) > 0 and args.output in sfr_df['output'].values:
            sfr = sfr_df[sfr_df['output'] == args.output]['sfr'].values[0]
            args.current_redshift = sfr_df[sfr_df['output'] == args.output]['redshift'].values[0]
            
            try:
                # ------isolated child worker prevents C-level segfaults & memory leaks--------
                args.diskrad, log_mstar_from_snap, acc_rate_shell, acc_rate_ballistic = _process_snapshot_in_child(args)

                # ------determining stellar mass from profile--------                
                _, mgas, mstar, half_mass_radius = get_masses_and_re(args, get_re_using='gas_HI_mass')
                log_mstar_from_profile = np.log10(mstar)
                log_mgas_from_profile = np.log10(mgas)

                # ------appending to dataframe----------
                df_row = pd.DataFrame([[args.halo, args.output, args.current_redshift, sfr, args.diskrad, log_mstar_from_snap, log_mstar_from_profile, log_mgas_from_profile, half_mass_radius, acc_rate_shell, acc_rate_ballistic]], columns=columns)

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
    if rank == 0:
        merge_and_load_existing(output_dfname, args)

    print_master(f'Saved dataframe as {output_dfname}', args)

    if ncores > 1: print_master('Parallely: time taken for ' + str(total_snaps) + ' snapshots with ' + str(ncores) + ' cores was %s' % timedelta(seconds=(datetime.now() - start_time).seconds), args)
    else: print_master('Serially: time taken for ' + str(total_snaps) + ' snapshots with ' + str(ncores) + ' core was %s' % timedelta(seconds=(datetime.now() - start_time).seconds), args)