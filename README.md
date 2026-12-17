DIRECTORY: `foggie_craft`
AUTHORS: Apurba Bera, Ayan Acharyya
LAST UPDATED: 17/12/2026

# foggie_craft

This directory contains a set of Python scripts to analyse electron density profiles, projections, dispersion measures (DM), star formation rates, accretion rates, metallicity profiles, etc. in the [FOGGIE](https://foggie.science) cosmological zoom-in simulations (Enzo outputs, analysed with `yt`).
These scripts were triggered by the FOGGIE–Curtin (CRAFT) collaboration, mainly to predict the host-galaxy contribution to the DM of fast radio bursts (FRBs).

The main science threads are:

- **Electron density and FRB host DM**: 3D fixed-resolution buffers (FRBs, here meaning *fixed resolution buffers*) of gas and electron density, radial profiles, line-of-sight (LoS) DMs, DM vs impact parameter fits, and DM estimates for observed FRB hosts.
- **Galaxy properties**: stellar mass, SFR, hot gas mass, disk size and gas accretion rates for many FOGGIE snapshots, the star-forming main sequence, and accretion rate vs SFR surface density.
- **Gas-phase metallicity**: radial and vertical (edge-on) metallicity profiles, including FOGGIE dwarf runs.

Each script has a detailed description (and usually example commands) at the top of the file. This README summarises them.
[For gas-phase metallicity analysis scripts by Ayan Acharyya, see also the `gas_metallicity` directory in the FOGGIE repository.]

## Contents

- [Requirements and setup](#requirements-and-setup)
- [Repository structure](#repository-structure)
- [Scripts](#scripts)
- [Command-line options](#command-line-options)
- [Usage examples](#usage-examples)
- [Running on Pleiades](#running-on-pleiades)
- [Notes and caveats](#notes-and-caveats)

## Requirements and setup

### Python packages

Imported by `craft_header.py` and `foggie_header.py`:

- `numpy`, `scipy`, `pandas`, `matplotlib`, `astropy`, `uncertainties`
- `yt` (version 3 or 4; `foggie_craft_utils/yt_fields.py` handles both)
- `datashader`, `seaborn`, `cmasher`, `mplcyberpunk`
- `mpi4py` (for the MPI-parallel scripts)
- `statsmodels` (used by `plotfns.py`)
- `moviepy` (used by `electron_density_spherical.py` to make movies)

The script headers mention several Conda environments (`astroconda`, `pyt312`), and the PBS job scripts use `py380` on Pleiades.

### FOGGIE code and data

- `craft_header.py` and `foggie_header.py` import helpers from the local `foggie_craft_utils/` package (`get_run_loc_etc`, `foggie_load`, `consistency`, `yt_fields`, `util`, etc.). These are copies or adaptations of FOGGIE repository utilities, so most of the code does not need the full `foggie` package installed. Run the scripts from inside this directory (or add it to your `PYTHONPATH`).
- Some scripts import modules that are not in this repository:
  - `craft_utils.py` and `submit_jobs.py` do `from util import ...`.
  - `electron_density_spherical.py` imports `datashader_movie` (from `foggie/gas_metallicity/` in the FOGGIE repository).

  So the relevant FOGGIE repository directories must be on your `PYTHONPATH` for these scripts.
- Data paths are set in two places. Edit them for your own machine:
  - `foggie_craft_utils/get_run_loc_etc.py` maps `--system` (`ayan_local`, `ayan_hd`, `ayan_ssd`, `ayan_pleiades`) to the FOGGIE simulation directory, the output directory and the FOGGIE code path. Use `--foggie_dir` to override the simulation directory (for example, for the low-redshift dwarf runs).
  - `globalpars.py` sets `root_dir` and the derived `data/`, `losdms/` and `plots/` directories used by the DM analysis scripts. It also sets global DM-analysis parameters (impact-parameter bins, inclination bins, stellar mass and SFR bin edges, search windows for matching observed hosts, etc.).
- Some scripts need FOGGIE halo-info files (halo centre tracks, `halo_c_v`, smoothed centre files used with `--use_cen_smoothed`, SFR and mass tables), found through the code path from `get_run_loc_etc`.

## Repository structure

```
foggie_craft/
├── craft_header.py, craft_utils.py      # lightweight header + utilities (+ parse_args) for the DM/CRAFT analysis scripts
├── foggie_header.py                     # full header (yt, datashader, ...) for scripts that load FOGGIE snapshots
├── globalpars.py                        # global paths and DM-analysis parameters
├── auxfns.py, nefns.py, plotdm.py, plotfns.py   # helper function modules
├── *.py                                 # analysis and plotting scripts (see below)
├── submit_jobs*.py                      # wrappers to create and submit PBS jobs on Pleiades
├── jobscript_*.sh, jobscript_template_ayan_pleiades.txt   # PBS job scripts / template
├── foggie_craft_utils/                  # local copies of FOGGIE utility modules
└── destination/                         # (empty)
```

## Scripts

The table below lists all 38 top-level `.py` files, grouped by theme. **Parser** shows where the command-line options come from (see [Command-line options](#command-line-options)): `craft` = `craft_utils.parse_args()`, `foggie` = `foggie_craft_utils/util.py:parse_args()`, `own` = own `argparse` parser, `argv` = positional `sys.argv` arguments, `–` = module with no command-line interface.

### Headers, utilities and helper modules

| File | Parser | Description |
|------|--------|-------------|
| `craft_header.py` | – | Imports packages and declares global variables (e.g. cosmology: flat ΛCDM, H0 = 69.5, Ωm = 0.285) for the FOGGIE–CRAFT code. Does not import `yt`. |
| `craft_utils.py` | – | Generic utility functions (fitting functions, plotting helpers such as `annotate_axes`, `save_fig`, `setup_plot_style`, printing helpers) and the master `parse_args()` for the DM analysis scripts. |
| `foggie_header.py` | – | Imports packages (including `yt` and `datashader`), FOGGIE utilities and global dictionaries (fields, units, labels, colormaps) for scripts that work directly on FOGGIE snapshots. |
| `globalpars.py` | – | Globally defined paths and parameters that are not changed often (data/LoS/plot directories, impact-parameter and inclination bins, mass and SFR bin edges, etc.). |
| `auxfns.py` | – | Auxiliary functions for DM-related quantities: radial n_e profiles, inclination of a vector, impact factor of a LoS, distance from the major axis. |
| `nefns.py` | – | Functions to analyse electron density in simulated cubes (reading FITS cubes, n_e profiles, LoS DMs). |
| `plotdm.py` | – | Plotting functions for the original DM pipeline (n_e radial profiles, DM vs impact factor, DM at fixed inclination). |
| `plotfns.py` | – | Plotting and fitting functions for the DM analysis (2D/1D DM vs impact factor, CGM DMs, DM-parameter fits vs stellar mass and SFR, SFMS). |

### Electron density, FRB cubes and projections

| Script | Parser | Description |
|--------|--------|-------------|
| `make_3D_FRB_electron_density.py` | foggie | Makes a 3D fixed resolution buffer of gas density and electron number density, saves it as a multi-extension FITS file, and can plot it along a chosen line of sight. MPI-enabled. |
| `make_dwarf_FRB.py` | foggie | Computes DM contributions along various LoS from a single snapshot of a dwarf galaxy. |
| `make_halo_c_v.py` | foggie | Reads a file with information about the dwarf runs and converts it into the format of `halo_c_v` files. |
| `electron_density_projections.py` | foggie (legacy, see notes) | Plots projected gas density, electron density and the electron density profile in one figure, for all 3 projections. Can stitch the PNGs into a movie. |
| `electron_density_spherical.py` | foggie (legacy, see notes) | Plots spherical (3D) gas density, electron density and profile in one figure. Can stitch the PNGs into a movie. |
| `plot_projected_electron_density.py` | foggie (legacy, see notes) | Plots the parameterised projected electron density profile as a function of SFR and stellar mass for all halos and snapshots in one plot. |
| `plot_spherical_electron_density.py` | foggie (legacy, see notes) | Plots the parameterised 3D electron density profile as a function of SFR and stellar mass for all halos and snapshots in one plot. |
| `plot_projected_gas_density.py` | foggie (legacy, see notes) | Plots projected gas density for given snapshot(s), face-on and edge-on, in one plot. |
| `make_projection_plots_from_FRB.py` | craft | Makes projection plots from the saved 3D FRB cubes, for the FRB paper. |
| `make_phase_plot.py` | foggie | Makes a phase plot (e.g. T vs ρ) colour-coded or weighted by electron density with `datashader`, for a list of FOGGIE snapshots. MPI-enabled. |
| `make_lasso_phase_plot.py` | foggie | Makes an electron-density-weighted phase plot for one snapshot. You can lasso regions on it to make the matching physical projection plots. |

### Dispersion measure (DM) analysis

| Script | Parser | Description |
|--------|--------|-------------|
| `gethostdm.py` | argv | Original script (AB, Aug 2024) to estimate FRB host-galaxy DM from a single simulated electron density cube. Arguments: `<FITS file> <mode> <nfixpts> <scale/kpc>`. Modes: `profile`, `losdm`, `pltdm`, `dmscat`. |
| `gethostdm_all.py` | argv | MPI version for all cubes. Arguments: `<mode> <nfixpts> <extent/ckpc> <scale/kpc> [filename]`. Modes: `profile`, `plot_profile`, `losdm`, `pltdm`, `dmscat`. |
| `gethostdm_all_series.py` | argv | Serial (non-MPI) version of `gethostdm_all.py`, with the same arguments and modes. |
| `dmplot.py` | craft | Estimates and plots host DM from the simulated cubes. `--mode` options: `lsmzsfr`, `lsmzsfr_inc2d`, `indi`, `plot_indi`, `halo`, `plot_halo`, `cgm`, `proj`/`projection`, `plot_2d_radius_ratio`, `plot_2d_param_comp`, `plot_1d_param_comp`, `plot_1d_2d_comp`. |
| `radialplot.py` | craft | Radial profiles of electron (`--quant electron`) or gas (`--quant gas`) density, binned by stellar mass, SFR, redshift and inclination. `--mode` options: `lsmzsfr`, `indi`, `halo`. |
| `plots_for_frb_paper.py` | craft | Makes the plots for the FRB paper: DM vs impact factor per mass bin, radial profiles, DM-parameter fits, LaTeX tables, FOGGIE snapshot projections. |
| `compute_host_dm.py` | craft | Estimates the DM of observed FRB host galaxies from their properties (from an input catalogue) and the FOGGIE models. Makes comparison, distribution and scaling-relation plots. |

### Stellar mass, SFR, gas and accretion

| Script | Parser | Description |
|--------|--------|-------------|
| `get_mass_sfr.py` | foggie | Derives stellar masses and SFRs for a list of FOGGIE snapshots (writes a dataframe). Can plot the SFH. MPI-enabled. |
| `get_hotgas_sfr.py` | foggie | Derives hot gas masses and SFRs for a list of FOGGIE snapshots. Can plot the SFH or SFR vs hot gas mass. MPI-enabled. |
| `get_sfr_accretion.py` | foggie | Derives stellar masses, disk size, SFRs and accretion rates (shell-based and ballistic) for a list of FOGGIE snapshots. MPI-enabled, with per-rank checkpoints. |
| `make_himass_df.py` | foggie (legacy, see notes) | Makes a dataframe with HI mass, stellar mass, SFR, etc. within a given distance from the centre, for a set of FOGGIE snapshots. |
| `plot_sfms.py` | craft | Plots stellar (or gas) mass vs SFR of FOGGIE snapshots, with the Popesso+23 star-forming main sequence for comparison. |
| `plot_sfr_accretion.py` | craft | Plots accretion rate surface density vs SFR surface density of FOGGIE snapshots. Fits a power law per stellar-mass bin and saves the fit parameters as a CSV. |

### Metallicity profiles

| Script | Parser | Description |
|--------|--------|-------------|
| `get_foggie_metallicity_profile.py` | foggie | Gets the radial metallicity profile of given FOGGIE snapshots (writes a dataframe). |
| `get_foggie_vertical_metallicity_profile.py` | foggie | Gets the vertical (edge-on) metallicity profile of given FOGGIE snapshots, from edge-on projected metallicity maps. |
| `get_foggie_vertical_metallicity_profile_in_re.py` | foggie | Bins the edge-on metallicity maps (made by the script above) in conical bins along the minor and major axes, in units of R/Re. It uses the same R/Re bins as the observed stacked analysis, so FOGGIE can be compared to the observed stack. |
| `combine_foggie_vertical_metallicity_profile.py` | craft | Combines the binned vertical metallicity profiles of several halos/snapshots into one plot. |

### Job submission (NASA Pleiades)

| Script | Parser | Description |
|--------|--------|-------------|
| `submit_jobs.py` | own | Python wrapper to create and submit one or more PBS jobs on Pleiades, from `jobscript_template_ayan_pleiades.txt`. |
| `submit_jobs_specific_redshifts.py` | own | Same as `submit_jobs.py`, plus `--do_redshifts` to submit jobs only for snapshots closest to a given list of redshifts. |

### `foggie_craft_utils/`

| Module | Description |
|--------|-------------|
| `get_run_loc_etc.py` | Returns the simulation, output and code paths, track name, halo name, etc. for a given `--system`, `--halo` and `--run`. |
| `foggie_load.py` | `foggie_load()` / `load_sim()`: loads a FOGGIE snapshot with `yt`, finds the halo centre (from catalogue, smoothed catalogue or calculation) and sets up the refine box and disk-relative fields. |
| `foggie_utils.py` | Helper functions for FOGGIE (e.g. particle filters, dataset to dataframe). |
| `get_halo_center.py` | Gets the centre position of a halo and its x, y, z velocity components. |
| `get_proper_box_size.py` | Proper box size of a dataset, in kpc. |
| `get_refine_box.py` | Gets the refine box of a dataset from the halo track. |
| `consistency.py` | A set of consistent colormaps, label names, etc. |
| `yt_fields.py` | Custom `yt` derived-field definitions. |
| `util.py` | Generic utility functions (stellar mass and disk radius, Re, density cut, snapshot lists, centres, etc.) and the large FOGGIE `parse_args()`. |

### Other files

| File | Description |
|------|-------------|
| `jobscript_template_ayan_pleiades.txt` | PBS job template used by `submit_jobs*.py`. Placeholders such as `RUN_NAME`, `QNAME`, `NCPUS`, `CALLFILE` and `OPT_ARGS` are filled in automatically. |
| `jobscript_ldan_ghdm_all.sh` | PBS script that runs `gethostdm_all.py profile 150 100 0.5` with 16 MPI ranks on an LDAN node. |
| `jobscript_ldan_gmsfr.sh` | PBS script that runs `get_mass_sfr.py --system ayan_pleiades` with 16 MPI ranks on an LDAN node. |
| `CLAUDE.md`, `CLAUDE1.md` | Context notes for AI coding assistants (model conventions, open questions). |

## Command-line options

There are two main argument parsers. Run any script with `--help` to see the full list with defaults. `argparse` accepts unique prefixes, so the examples use short forms such as `--lsm` (for `--lsm_bin_edges`), `--inc` (`--inc_bin_edges`), `--lsfr` (`--lsfr_bin_edges`), `--z` (`--z_range`), `--plot_dist` (`--plot_distribution`), `--call` (`--callfunc`) and `--mem` (`--memory`).

### 1. `craft_utils.parse_args()` (DM / FRB-paper scripts)

Used by: `dmplot.py`, `radialplot.py`, `plots_for_frb_paper.py`, `compute_host_dm.py`, `make_projection_plots_from_FRB.py`, `plot_sfms.py`, `plot_sfr_accretion.py`, `combine_foggie_vertical_metallicity_profile.py`.

**General**

| Option | Default | Description |
|--------|---------|-------------|
| `--system` | `ayan_local` | Which system you are on (sets paths via `get_run_loc_etc`) |
| `--run` | `nref11c_nref9f` | Simulation run |
| `--halo` | `8508` | Halo ID(s), comma-separated (8508 = Tempest) |
| `--output` | `RD0027` | Snapshot (RD0027 is z = 1) |
| `--projection` | `x` | Line-of-sight axis |
| `--pwd` | off | Use the current working directory |
| `--do_all_halos` | off | Loop over all available halos |
| `--docomoving` | off | Treat `--upto_kpc` (and the data/plot directories) as comoving |
| `--upto_kpc` | None | Radial extent in kpc |
| `--sample` | `high_mass` | `high_mass` or `low_mass` sample |
| `--silent`, `--debug` | off | Suppress prints / debug mode |
| `--clobber` | off | Overwrite existing outputs |

**Plotting**

| Option | Default | Description |
|--------|---------|-------------|
| `--fontsize` | 8 | Font size of plot labels |
| `--fontfactor` | 1.0 | Font size scaling factor |
| `--hide` | off | Close plots after creating them |
| `--keep` | off | Keep previously displayed plots on screen |
| `--xmin`, `--xmax`, `--ymin`, `--ymax` | None | Axis limits |
| `--ncolbins` | None | Number of colour bins for datashader categories |
| `--cmap` | `tab20` | Colormap |
| `--set_ylin` | off | Linear y-axis |
| `--fortalk` | off | Style plots for a talk (saved in `plots_for_talk/` instead of `plots_for_paper/`) |
| `--forpaper` | off | Style plots for the paper |
| `--multi_panel` | off | Put all subplots in one multi-panel figure |

**`dmplot.py` / `radialplot.py`**

| Option | Default | Description |
|--------|---------|-------------|
| `--mode` | `lsmzsfr` | Run mode (see script table) |
| `--rangekpc` | -1 | Extent in kpc. -1 means 100 kpc (`high_mass`) or 50 kpc (`low_mass`) |
| `--reskpc` | 0.5 | Cell size in kpc |
| `--resfile_prefix` | `all_lsm` | Prefix of the results file (inside the data directory) |
| `--dm_bin_par` | `impf` | Parameter for DM radial binning (impact parameter) |
| `--quant` | `electron` | Quantity for radial profiles: `electron` or `gas` |

**Parameter bins (`plots_for_frb_paper.py` and others)**

| Option | Default | Description |
|--------|---------|-------------|
| `--inc_bin_edges` | `0,90` | Inclination bin edges (degrees) |
| `--lsm_bin_edges` | `all` | log stellar mass bin edges. `all` means 8.4–11.4 (`high_mass`) or 8.4–9.4 (`low_mass`) |
| `--lsfr_bin_edges` | `-10,10` | log SFR bin edges. `all` uses `all_lsfr_bin_edges` from `globalpars.py` |
| `--z_range` | `0,1` | Redshift range |
| `--fit_robust` | off | Use robust fitting |
| `--regres` | None | Regression algorithm (e.g. `linear`) |
| `--plot_foggie_snaps` | off | Plot FOGGIE snapshot projections and radial profiles |
| `--plot_dm_lsm` | off | Plot DM vs impact factor for a given mass range |
| `--plot_dm_all_lsm` | off | Plot DM vs impact factor for all mass ranges |
| `--plot_dm_fit` | off | Plot DM0 and r0 vs log stellar mass |
| `--make_latex_table` | off | Convert the DM-parameter table to LaTeX |

**`compute_host_dm.py`**

| Option | Default | Description |
|--------|---------|-------------|
| `--input_cat` | `frbcat0_withdms.txt` | Observed FRB host catalogue (inside `root_dir`) |
| `--input_fg_cat` | `fgcat0.txt` | Observed foreground catalogue (inside `root_dir`) |
| `--plot_compare` | off | Compare DMs from different methods |
| `--plot_distribution` | off | Plot the DM distribution |
| `--plot_scaling` | off | Plot scaling relations between DM and host properties |
| `--plot_all` | off | Make all available plots |

### 2. `foggie_craft_utils/util.py: parse_args()` (scripts that load FOGGIE snapshots)

Used by scripts that import `foggie_header` (`make_3D_FRB_electron_density.py`, `make_dwarf_FRB.py`, `make_halo_c_v.py`, `make_phase_plot.py`, `make_lasso_phase_plot.py`, `get_mass_sfr.py`, `get_hotgas_sfr.py`, `get_sfr_accretion.py`, `get_foggie_*metallicity_profile*.py`, and the legacy scripts listed in the notes). This parser is shared with the wider FOGGIE codebase and defines about 250 options, many for other projects (mock IFU cubes, HII regions, etc.). The ones most relevant here are below.

**Simulation and snapshot selection**

| Option | Default | Description |
|--------|---------|-------------|
| `--system` | `ayan_local` | Which system you are on |
| `--foggie_dir` | None | Directory of the dataset. Overrides the path set by `--system` |
| `--run` | `nref11c_nref9f` | Simulation run |
| `--halo` | `8508` | Halo ID(s), comma-separated |
| `--output` | `RD0042` | Snapshot(s): comma-separated, or a range with `-` |
| `--snapnumber` | None | Snapshot number (builds `RDxxxx`, or `DDxxxx` with `--use_onlyDD`) |
| `--do_all_sims` | off | Run on all snapshots of the given halo |
| `--do_all_halos` | off | Loop over all available halos |
| `--use_onlyRD`, `--use_onlyDD` | off | Use only RD or only DD snapshots |
| `--nevery` | 1 | Use every n-th snapshot with `--do_all_sims` |
| `--snap_start`, `--snap_stop` | 0, 10000 | Snapshot index range with `--do_all_sims` |
| `--start_index` | 0 | Index in the snapshot list to start from |
| `--use_cen_smoothed` | off | Use the smoothed halo-centre file |
| `--pwd`, `--forcepath` | off | Path handling overrides |

**Spatial extent and resolution**

| Option | Default | Description |
|--------|---------|-------------|
| `--upto_kpc` | None | Radial extent in kpc |
| `--upto_re` | 2.0 | Radial extent in multiples of Re |
| `--docomoving` | off | Treat `--upto_kpc` as comoving |
| `--res` | `0.1` | Spatial resolution(s) in kpc, comma-separated |
| `--galrad` | 20 | Radial extent for computations, in kpc |
| `--fullbox` | off | Use the full refine box, ignoring `--galrad` |
| `--projection` | `x` | Line-of-sight axis |
| `--use_density_cut` | off | Apply a density cut to select only the disk |
| `--nbins` | 200 | Number of bins |

**Plotting and phase plots**

| Option | Default | Description |
|--------|---------|-------------|
| `--xcol`, `--ycol`, `--colorcol` | `density`, `temp`, `edensity` | Quantities for the x axis, y axis and colour of phase plots |
| `--weight` | None | Quantity to weight by (e.g. `edensity`) |
| `--selcol` | off | Also select in colour space (lasso plots) |
| `--interactive` | off | Interactive mode |
| `--xmin`, `--xmax`, `--ymin`, `--ymax`, `--cmin`, `--cmax` | None | Axis and colour limits |
| `--cmap` | None | Colormap |
| `--nocolorcoding` | off | Make plots without colour coding |
| `--fontsize` | 15 | Font size |
| `--fontfactor` | 1.2 | Font size factor |
| `--fortalk`, `--forpaper` | off | Plot styles for talks or papers |
| `--keep` | off | Keep previous plots on screen |
| `--noplot` | off | Skip all plotting |

**Outputs and run control**

| Option | Default | Description |
|--------|---------|-------------|
| `--clobber` | off | Overwrite existing outputs |
| `--clobber_plot` | off | Overwrite existing plots |
| `--write_file` | off | Write results to file |
| `--silent`, `--debug`, `--dryrun` | off | Quiet, debug, or dry-run (loop and print only) mode |

**Script-specific**

| Option | Default | Used by | Description |
|--------|---------|---------|-------------|
| `--plot_3d` | off | `make_3D_FRB_electron_density.py` | Plot the 3D FRB |
| `--do_only_plot` | off | `make_3D_FRB_electron_density.py` | Only plot the FRB, without saving it |
| `--dont_use_wider_file` | off | `electron_density_spherical.py` | Do not reuse files that cover a wider radial extent |
| `--plot_sfh` | off | `get_mass_sfr.py`, `get_hotgas_sfr.py` | Plot the star formation history |
| `--plot_sf_hgm` | off | `get_hotgas_sfr.py` | Plot SFR vs hot gas mass |
| `--Zgrad_den` | `kpc` | `make_himass_df.py` | Metallicity gradient normaliser (`kpc` or `re`) |

### 3. `submit_jobs.py` / `submit_jobs_specific_redshifts.py`

| Option | Default | Description |
|--------|---------|-------------|
| `--callfunc` | `filter_star_properties` | Script to run (without `.py`) |
| `--system` | `ayan_pleiades` | System |
| `--proj` | `s2358` | PBS group/project code |
| `--queue` | `long` | PBS queue (`ldan` forces one LDAN node) |
| `--nnodes`, `--ncores`, `--ncpus` | 1, None, None | Resources |
| `--nhours`, `--nmins` | None, 0 | Walltime |
| `--proc` | `has` | Processor model |
| `--memory` | None | Memory request (e.g. `1500GB`) |
| `--aoe` | None | AOE option |
| `--start`, `--stop` | 1, 1 | Job index range |
| `--halo`, `--run` | None, `nref11c_nref9f` | Halo(s) and run |
| `--do_all_halos`, `--do_all_sims` | off | Submit for all halos / all snapshots |
| `--snapstart`, `--snapstop` | 30, 30 | Snapshot range |
| `--galrad` | None | Galaxy radius passed on to the script |
| `--prefix` | None | Job-name prefix |
| `--opt_args` | `''` | Extra arguments passed to the called script (quoted string) |
| `--dryrun` | off | Write job scripts without submitting |
| `--do_redshifts` | None | (`submit_jobs_specific_redshifts.py` only) comma-separated list of target redshifts |

## Usage examples

These examples are taken from the script headers. They are written to be run from within IPython (`run script.py ...`). Use `python script.py ...` from a shell, or `mpiexec -n N python script.py ...` for the MPI-enabled scripts.

**3D FRB cubes and projections**
```
run make_3D_FRB_electron_density.py --system ayan_hd --halo 4123 --res 1 --upto_kpc 10 --output RD0038 --clobber --plot_3d --use_cen_smoothed
run make_3D_FRB_electron_density.py --system ayan_local --halo 8508 --res 0.5 --upto_kpc 100 --output RD0027 --clobber --use_cen_smoothed --do_only_plot
run make_dwarf_FRB.py --system ayan_pleiades --foggie_dir /nobackupp19/aachary2/LowZRuns/ --halo 4123 --run 2520_5 --output DD1862 --upto_kpc 50 --res 0.5
run make_projection_plots_from_FRB.py --system ayan_local --halo 8508 --output RD0027 --upto_kpc 100 --reskpc 0.5
run plot_projected_gas_density.py --system ayan_local --halo 8508 --upto_kpc 200 --output RD0027 --docomoving
run electron_density_projections.py --system ayan_hd --halo 4123 --upto_kpc 50 --res 0.2 --output RD0038 --docomoving --nbins 100 --clobber_plot
```

**Phase plots**
```
run make_phase_plot.py --system ayan_hd --halo 4123 --upto_kpc 100 --output RD0038,RD0042 --use_cen_smoothed --xcol density --ycol temp --colorcol edensity
run make_phase_plot.py --system ayan_local --do_all_halos --upto_kpc 100 --use_cen_smoothed --weight edensity
run make_lasso_phase_plot.py --system ayan_local --halo 2878 --output RD0038 --upto_kpc 100 --use_cen_smoothed --weight edensity --selcol
```

**DM analysis**
```
run dmplot.py --mode lsmzsfr --rangekpc 200 --reskpc 0.5 --z_range 0,6 --inc 0,90 --lsm 9.5,10.5 --lsfr 0,0.5 --resfile_prefix all_lsm
run dmplot.py --mode indi --lsm 8.6,9.4 --z_range 0,1 --inc 0,90 --sample low_mass   # for dwarfs
run dmplot.py --mode cgm --z_range 0.01,0.7 --inc 0,90
run dmplot.py --mode proj --halo 2878 --output RD0041 --z_range 0.0,0.7 --inc 80,90
run radialplot.py --quant gas --mode lsmzsfr --lsm all --multi_panel
run plots_for_frb_paper.py --plot_dm_lsm --lsm 10.75,11,11.25,11.5 --inc 0,30,80,90 --multi_panel
run plots_for_frb_paper.py --plot_dm_fit --fit_robust --resfile_prefix binby_lsm_lsfr
run plots_for_frb_paper.py --make_latex_table --resfile_prefix all_lsm
run compute_host_dm.py --input_cat frbcat0_withdms.txt --z 0.01,0.7 --plot_dist --plot_scaling --clobber
```

**Masses, SFRs and accretion**
```
run get_mass_sfr.py --system ayan_local --do_all_halos --plot_sfh --fontsize 8
run get_hotgas_sfr.py --system ayan_local --do_all_halos --upto_kpc 10 --plot_sf_hgm
run get_sfr_accretion.py --system ayan_pleiades --do_all_halos --do_all_sims
run make_himass_df.py --system ayan_hd --Zgrad_den kpc --upto_kpc 10 --forpaper --halo 8508 --output RD0042 --write_file
run plot_sfms.py --sample high_mass --z_range 0,2
run plot_sfr_accretion.py
```

**Metallicity profiles**
```
run get_foggie_metallicity_profile.py --system ayan_ssd --halo 8508 --run nref11c_nref9f --output RD0027 --upto_kpc 20
run get_foggie_vertical_metallicity_profile.py --system ayan_ssd --halo 2392 --run 2162_39 --output DD1360 --upto_kpc 5
run get_foggie_vertical_metallicity_profile_in_re.py --system ayan_local --do_all_halos
run combine_foggie_vertical_metallicity_profile.py --halo 2392,4123,5016 --upto_kpc 10
```

**Original DM pipeline (positional arguments)**
```
mpiexec -n 16 python gethostdm_all.py profile 150 100 0.5
```

## Running on Pleiades

Use `submit_jobs.py` to create a PBS script from `jobscript_template_ayan_pleiades.txt` and submit it, e.g.:

```
run submit_jobs.py --call make_3D_FRB_electron_density --system ayan_pleiades --do_all_halos --queue ldan --mem 1500GB --prefix frb --opt_args "--res 1 --upto_kpc 10 --output RD0027,RD0042 --docomoving --use_cen_smoothed"
run submit_jobs_specific_redshifts.py --call plot_projected_gas_density --system ayan_pleiades --do_all_halos --queue ldan --mem 1500GB --prefix ppgd --do_redshifts 5,4,3,2,1,0 --opt_args "--upto_kpc 200 --use_cen_smoothed"
```

Add `--dryrun` to write the job script without submitting it. The ready-made `jobscript_ldan_*.sh` files can be submitted directly with `qsub`.

## Notes and caveats

- **Legacy `parse_args` signature.** `electron_density_projections.py`, `electron_density_spherical.py`, `plot_projected_electron_density.py`, `plot_spherical_electron_density.py`, `plot_projected_gas_density.py` and `make_himass_df.py` call `parse_args('8508', 'RD0042')`. This matches `parse_args(haloname, RDname)` in the FOGGIE repository's `utils/util.py` and `electron_density/util.py`. The local `foggie_craft_utils/util.py` defines `parse_args(fast=False)`, so these scripts may need updating, or need the FOGGIE repository version of `util`, to run.
- **Which parser is used** depends on import order. For example, the `get_foggie_*metallicity_profile*.py` scripts import `craft_utils` first and then `foggie_header`, so the `foggie_craft_utils/util.py` parser is the one used.
- The `compute_host_dm.py` header has an example with `--use_sfr`, but that option is not defined in the current `craft_utils.parse_args()`.
- Hard-coded paths in `globalpars.py`, `foggie_craft_utils/get_run_loc_etc.py`, `submit_jobs*.py` and the PBS scripts point to the authors' machines and must be changed for other users.
- See `CLAUDE.md` / `CLAUDE1.md` for the physical conventions (ISM density cut, disk radius, accretion-rate definitions, Σ_SFR) and the open questions in the accretion / metal-mixing-timescale analysis.
