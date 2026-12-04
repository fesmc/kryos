---
title: "CISM"
---

The ice backend `cism` runs the Glissade dycore of the Community Ice Sheet Model
([CISM](https://github.com/ESCOMP/CISM)) as the ice of a domain. kryos drives it through
`cism_api`, a host interface in the CISM fork
[fesmc/CISM](https://github.com/fesmc/CISM), branch `kryos-api` (based on
`trough`): initialise from fields in memory or from a CISM restart file, set the forcing and
the bed, run to a time, read the state and the mean mass fluxes, write CISM's own output and
restart files. The fork changes CISM as little as possible (the host interface in its own
module `cism_api`), so that it follows upstream. The design and its decisions are in
[docs/dev/cism-backend-design.md](dev/cism-backend-design.md).

- **Build:** `cism=1`. `config/common.mk` expects a checkout or symlink `cism` (the fork, branch
  `kryos-api`) built by CISM's own CMake script, not by `make` (`configme install kryos` offers to
  clone it at the commit `.configme/manifest.toml` pins):

  ```bash
  git clone -b kryos-api https://github.com/fesmc/CISM.git cism
  cd cism/builds/levante-intel && bash levante-intel-cmake.sh ../.. && source levante-intel-modules && make -j 8
  ```

  Then build kryos in the same environment (`source cism/builds/levante-intel/levante-intel-modules`):
  `make kryos cism=1 yelmo=0`. CISM is an MPI code: kryos links the MPI libraries of CISM's
  `mpif90` (`CISM_MPIFC`; `CISM_MPILIBS` is its link line, from OpenMPI or Intel MPI) and MKL
  for the BLAS of CISM's SLAP solvers (`CISM_BLAS`); the build directory is `CISM_BUILD`
  (default `cism/builds/levante-intel`). Start `kryos.x` with `srun -n 1`. CISM runs on one
  rank; OpenMP in kryos is unaffected.
- **albedo:** the same with `cism/builds/albedo-intel` (ifx 2024.0, Intel MPI 2021.6) and
  `make kryos cism=1 yelmo=0 CISM_BUILD=cism/builds/albedo-intel`. Not OpenMPI 4.1.3: with it
  CISM's periodic halo update writes wrong values (the dome test stops at its first step).
- **Select:** `backend = "cism"` in the ice instance group of a domain; the keys are those of
  the template `[ice_cism]` in
  [`input/kryos_defaults.nml`](https://github.com/fesmc/kryos/blob/main/input/kryos_defaults.nml):
  `config` (CISM config file, `{domain}` and `{grid_name}` replaced), `cism_groups` (prefix of the
  instance's CISM groups in the par file, below), `dt_cism` (CISM time step [yr]), `out_cism`
  (schedule of CISM's output file) and `cism_vars` (its variables).
- **Source:** [`src/backends/ice/kryos_ice_cism.f90`](https://github.com/fesmc/kryos/blob/main/src/backends/ice/kryos_ice_cism.f90);
  the API: `cism_api/cism_api.F90` of the fork, tested against `cism_driver` by
  `tests/cism_api/run_tests.sh` (bit for bit, restart round trips).
- **Par files:** both domains share `par/cism/base.config`. `par/kryos_Greenland_cism.nml`
  (groups `&cism_grl_*`): no floating ice (`float_zero`), a constant power law.
  `par/kryos_Antarctica_cism.nml` (groups `&cism_ant_*`; ice on ANT-32KM, sub-shelf melt from
  `marine_shelf`): ice shelves, the calving front held at its initial position (`grid_mask`),
  Schoof friction with a Coulomb coefficient by bed elevation, sub-shelf melt weighted by the
  floating fraction (`grounding_line_bmlt = floating_fraction`). `runme` copies `par/cism` into
  each run folder (`dir-special` in `.runme/info.json`).

## What kryos sets, what the par file sets and what CISM's config sets

Three layers, each overriding the one before:

1. **CISM's config file** (`config`): the physics shared by the instances (velocity solver,
   thermal model, flow law, ...). The initial fields come from kryos in memory, so it has no
   `[CF input]`. It must set `smb_input_units = mm_we_per_yr` (`[climate]`) and
   `bmlt_float_method = file` (`[basal_melt]`); `geothermal_method = file` (`[geothermal]`) uses
   the imported `Q_geo`.
2. **The instance's CISM groups** in the par file: with `cism_groups = "cism_ant"`, each group
   `&cism_ant_<section>` sets `key = value` of CISM's `[<section>]` (added or replaced), e.g.

   ```fortran
   &cism_ant_basal_physics
       sliding_law      = "schoof"
       coulomb_c_hi     = 0.5
   /
   ```

   Strings are quoted, lists comma or space separated; values go to CISM as text, and CISM's own
   parser reads them. Groups are per domain, so `runme -p cism_ant_basal_physics.coulomb_c_hi=0.4`
   and ensemble sampling reach one domain only, as for Yelmo's groups. The `[CF ...]` sections
   (spaces in their names) and the keys kryos sets cannot be set by a group (fatal). Each setting
   is logged with its group.
3. **kryos**: the grid (`[grid] ewn nsn dew dns`, the instance grid), the time (`[time] tstart dt
   tend`) and the output file (`[CF output] name frequency variables`, when `out_cism` is
   scheduled).

CISM stops at `cism_init` if a section or key of the result is read by no code (`cism_init` with
`strict`): a misspelt key or a key in the wrong section is an error, not a default silently kept.
`cism.log` lists each one.

## Exchange

| kryos | CISM | conversion |
|---|---|---|
| `smb` [kg m⁻² yr⁻¹] | `smb` [mm w.e. yr⁻¹] | none |
| `T_srf` [K] | `artm` [°C] | − 273.15 |
| `bmb_shlf` [kg m⁻² yr⁻¹], + = gain | `bmlt_float` [m ice yr⁻¹], + = melt | −bmb_shlf / ρ_i |
| `Q_geo` [W m⁻²], + = into the ice | `bheatflx` [W m⁻²], + = down | sign |
| `z_bed`, `z_sl` [m] | `topg`, `eus` | `topg = z_bed − z_sl`, `eus = 0` |
| exports `H_ice`, `f_grnd`, `f_ice` | `thck`, `f_ground_cell`, `thck > 0` | — |
| exports `z_bed`, `z_srf` | `topg`, `usrf` | `+ z_sl` |
| exports `dHidt`, `smb`, `bmb`, `cmb`, `mb_net` (MEAN) | mean fluxes of the last `cism_run` | × ρ_i; `bmb` = −melt; `cmb` = −(calving + removal + lateral melt); `mb_net` = ρ_i dHidt |
| export `M_ice` [Gt] | Σ thck dx dy ρ_i | — |

ρ_i is CISM's ice density (`[constants] rhoi`, default 910 kg m⁻³). Sea level enters CISM as a
shifted bed (`eus = 0`): only the gradient of `z_sl` acts on the ice, which is the same
dynamics as `eus = z_sl` for a uniform sea level; CISM's own files then show `topg` relative
to the local sea level. The static exports are the reference topography (`z_bed_ref`,
`H_ice_ref`, `H_ice_pd`) and `footprint` = 1 on the whole grid. `flotation` is binary with
CISM's densities (ρ_i H ≥ ρ_o (z_sl − z_bed)); the export `f_grnd` is CISM's own grounded
fraction.

## Initialisation and restart

`init` starts CISM from the reference topography of the instance grid. At `PASS_GEOMETRY` the
bed and sea level of geo go in and the diagnostic solve runs. At `PASS_STATE` (after the
boundary is prepared) CISM is started again from its current thickness with the surface
temperature, smb and heat flux, so that its temperature is initialised from them, as Yelmo's
state is initialised from its boundary. Every step: `prepare` sets the forcing and the bed,
`update` runs CISM from t0 to t1, which must be a whole number of `dt_cism`.

`restart_write` writes CISM's restart file `<instance>_restart.nc` in the bundle;
`restart_read` ends the instance and starts CISM again from that file (a continuation is bit
for bit; see Gate B in the design document).

## Output

Stream `cism` (`out_cism`): CISM's own file `<instance>_cism.nc` in the run folder, a record at
each scheduled time, with the variables of `cism_vars` (CISM's names). The default writer
(`out_2D`, `out_1D`) writes the exports as for any backend. CISM's log goes to `cism.log`.

## Limits

- One MPI rank: CISM in kryos is serial. Fine at 16–32 km.
- A fatal error in CISM stops the process (`mpi_abort`), as Yelmo's do.
- Floating ice needs two settings on a regridded topography (ANT-32KM): `calve_at_startup = .true.`
  removes the icebergs (thin floating patches with no grounded ice to hold them) before the first
  velocity solve, which is singular there; and `nonlinear_method = accelerated_picard` with
  `nonlinear_residual = relative_l2norm`, since CISM's absolute target (`l2norm`, 10⁻⁴) is not met
  on the larger domain (the velocity solve then stops at `nonlinear_maxiters` every step).
- Sub-shelf melt reaches CISM's floating ice as imported, but CISM decides where it applies:
  `grounding_line_bmlt = floating_fraction` (with `grounding_line_param = deluxe`) weights it by
  1 − `f_ground_cell`; the default `none` zeroes it in every cell grounded at its centre (on
  ANT-32KM half the melt delivered to floating ice). Cells ice-free at the start of a CISM step
  get no melt in that step (thin front cells refilled by advection).
- CISM's `trough` branch moves fast: pin the fork's commit and rerun `tests/cism_api` on a bump.
- No thermal forcing (`tf_shlf`) yet: sub-shelf melt comes in as `bmb_shlf`.
- An exact continuation needs zero velocities on the grid's edge: CISM's restart file holds the
  velocities on the inner vertices only. A grid with ice on its edge needs `global_bc = no_ice`
  (as `base.config`) or `no_penetration` with `restart_extend_velo = .true.`; with `outflow`
  a continuation differs from the uninterrupted run in the edge cells.
- The ice CISM removes at the grid's edge (`no_ice`: the cells next to the edge are kept ice free;
  `outflow`: ice that leaves the grid) is in no flux: `smb + bmb + cmb` misses it, `mb_net`
  (ρ_i dH/dt) and `M_ice` hold it. On GRL-16KM with `no_ice`, Σ(smb + bmb + cmb) − Σ mb_net is
  about 5·10⁻⁴ of Σ smb (Gate B). CISM does not track it (a TODO in `glissade.F90`).
