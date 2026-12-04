# CISM as an ice backend: API and adapter

Status: decided 2026-12-03 (section 8) and implemented: CISM fork `fesmc/CISM` (moved from
`alex-robinson/CISM` on 2026-12-04) branch `kryos-api`, kryos branch `ice-cism`; user documentation in [backend-cism.md](../backend-cism.md).
Section 9 records what was built where it differs from the proposal. Supersedes the CISM part of
yelmox `docs/_cism-backend-plan.md` (written against CISM 71291a4, before the
glissade/glide split) and implements phase 2 plan row 5 (`ice = cism`). Design
decision 11 (sea-level fold) still applies.

## 0. State checked

- CISM: `alex-robinson/CISM` branch `trough` c3e71652 (2026-12-03): ESCOMP main
  plus 247 cleanup commits by W. Lipscomb and two of ours (till, enthalpy BC).
  `main` of the fork equals ESCOMP main (5a37db2c).
- Built on Levante: `/work/ba1442/robinson/CISM` (trough), build dir
  `builds/levante-intel` with `levante-intel-cmake.sh`: ifx 2023.2 (the kryos
  compiler) through the `mpif90` of OpenMPI 5.0.8 (`OMPI_FC=ifx`), the netCDF the
  kryos stack uses, MKL 2022.0.1 for the BLAS that SLAP calls; `-O2 -fp-model
  precise`. `libglimmercismfortran.a` and `cism_driver` build without warnings
  that matter; `ldd` resolves everything with no module loaded.
- Run check: dome test, DIVA and SSA, 10 yr, 1 rank, `srun` (job 29474242, 15 s),
  `/work/ba1442/kryos-work/cism-smoke`. Volume steady (711 km³), 11 output records.
- CESM's cap (ESCOMP/CISM-wrapper main) and GLAD on trough read for the call
  sequence. The cap does not build against trough as is (it still uses the
  glide types); GLAD does.

## 1. What changed in CISM that shapes the design

1. **No serial build.** trough removed the non-MPI build (46965e46). Any host
   links MPI and calls `mpi_init` (or `parallel_initialise`) before CISM, then
   `parallel_set_info(comm, 0)`. kryos runs CISM on one rank.
2. **Glissade has its own types.** `glissade_global_type` (`glissade_types.F90`),
   `glissade_config` (`glissade_setup`), `glissade_io` (generated from
   `glissade_vars.def`). Fields: `model%geometry%{thck,usrf,lsrf,topg,cell_area}`,
   `model%climate%{smb,artm,acab,eus}`, `model%basal_melt%bmlt_float_external`,
   `model%temperature%bheatflx` (positive down), `model%grounding_line%f_ground_cell`,
   `model%calving%calving_thck`, `model%removal%removal_thck`, `model%time%{time,tinc,dt}`.
3. **`glissade_tstep` already ends with `glissade_diagnostic_variable_solve`**
   (glissade.F90:1266). So an update is a loop of `glissade_tstep` calls; the
   diagnostic solve is called separately only at init, after a restart, and
   after the host changes the geometry outside a step.
4. **Time is real years in glissade** (`glissade_tstep(model, time)`, `dt` in s
   from `[time] dt`). GLAD's integer hours (overflow at ~245 kyr, fixed 1-yr
   mass-balance window) are a GLAD issue only; we do not go through GLAD.
5. **External bed and sea level** still need the host to redo what
   `glissade_isostasy_solve` does only with isostasy on: the BC-dependent `topg`
   halo update and `glissade_marine_connection_mask` (glissade_isostasy.F90).
6. **SMB input:** with `smb_input_units = mm w.e./yr`,
   `glissade_prepare_climate_forcing` converts `climate%smb` to `acab`
   (`rhow = 1000`), so kryos `smb` [kg m⁻² yr⁻¹] goes in unchanged.
   `artm` is in °C. Sub-shelf melt: `whichbmlt_float = file` reads
   `bmlt_float_external`.

## 2. Two layers

```
kryos  ice_t ── kryos_ice_cism (adapter, kryos repo)      kryos vocabulary, units, fold, cadence
                     │  uses only
                     ▼
CISM   cism_api (new module, CISM fork)                    host-neutral: plain (nx,ny) dp arrays, CISM units
                     │
                     ▼
       glissade_config / glissade_initialise / glissade_tstep / glissade_diagnostic_variable_solve /
       glissade_io / glimmer_ncio / cism_parallel
```

- **`cism_api` lives in the CISM fork** (`cism_api/cism_api.F90`, compiled into
  `libglimmercismfortran.a`): it is the code that breaks when glissade
  internals move, so it is maintained, tested and possibly upstreamed with CISM.
  It knows nothing of kryos (no fesm-utils), so yelmox or CLIMBER-X could use it.
- **`kryos_ice_cism` lives in kryos** (`src/backends/ice/`, with
  `kryos_ice_cism_stub.f90`, `cism=1`), like `kryos_ice_yelmo`. It never touches
  `model%...` directly.

## 3. `cism_api`

One derived type per instance; all exchange arrays are `real(dp), (nx, ny)`
without halos, on CISM's grid (cell centres, x1/y1). The API converts to and from
the haloed arrays and does the halo updates.

```fortran
type, public :: cism_t
    type(glissade_global_type) :: model
    integer  :: nx = 0, ny = 0            ! global ewn, nsn (one rank: owned = global)
    real(dp) :: dx = 0, dy = 0            ! [m]
    real(dp) :: time = 0                  ! [yr] model time of the state
    real(dp) :: tinc = 0                  ! [yr] CISM time step
    ! accumulators of the last cism_run, see cism_get_fluxes
end type

! Process: once, before the first instance; after the last.
subroutine cism_api_mpi_init(comm)        ! comm optional: mpi_init if needed, then parallel_set_info(comm or MPI_COMM_WORLD, 0)
subroutine cism_api_mpi_end()             ! mpi_finalize, only if cism_api_mpi_init called mpi_init

! Instance
subroutine cism_init(cism, config_file, overrides, time, restart_file)
    ! ConfigRead(config_file); ConfigSetValue for each (section, key, value) of overrides;
    ! register_model; glissade_config; restart_file present: in_first -> file with ' restart ',
    ! options%restart = standard (GLAD's glad_read_restart_gcm); glissade_initialise;
    ! model%time%time = time; glissade_diagnostic_variable_solve; glissade_nc_fillall.
subroutine cism_set_forcing(cism, smb, artm, bmlt_float, bheatflx, thermal_forcing)
    ! all optional: smb [mm w.e. yr-1], artm [degC], bmlt_float [m ice yr-1, + = melt],
    ! bheatflx [W m-2, + down], thermal_forcing(nz_ocn,:,:) [K]; copy into the haloed fields + halo.
subroutine cism_set_bed(cism, topg, eus)
    ! topg [m], eus [m]; topg halo by global_bc, then glissade_marine_connection_mask.
subroutine cism_run(cism, t_end)
    ! glissade_tstep at time + tinc, ... until t_end (stops if (t_end - time)/tinc is not an
    ! integer); accumulates the applied mass fluxes over the call; CISM's own output is not written.
subroutine cism_diagnose(cism)            ! glissade_diagnostic_variable_solve on the current state
subroutine cism_get_state(cism, thck, usrf, topg, lsrf, f_ground, ice_mask, uvel_srf, vvel_srf)
subroutine cism_get_fluxes(cism, dthck_dt, smb, bmb, calving, removal)   ! means over the last cism_run [m ice yr-1]
subroutine cism_flotation(cism, thck, topg, eus, f_ground)              ! CISM's grounded fraction for any geometry
subroutine cism_write_output(cism)        ! CISM's [CF output] files now (glissade_io_writeall, forcewrite)
subroutine cism_write_restart(cism, file) ! one file, ' restart ' variables (the cap's glc_io_write_restart)
subroutine cism_end(cism)                 ! glissade_finalise without a final write, deregister
```

Small CISM change that comes with it (one commit, no change of results): factor
the topg halo and marine-mask tail of `glissade_isostasy_solve` into a public
`glissade_update_topg_derived(model)`, called there and by `cism_set_bed`. This
is the upstream-friendly form of decision 11's "trigger the halo update and
mask recompute".

**Test in the fork:** `cism_api_test` (a second executable, CMake option) runs
the dome cases through the API and compares the output with `cism_driver` bit
for bit; it also runs dome N steps, writes a restart, re-inits from it and
compares with an uninterrupted run.

## 4. `kryos_ice_cism`

| kryos | CISM | conversion |
|---|---|---|
| grid of the instance | `[grid] ewn nsn dew dns`, `global_bc = outflow` | overrides; one source of truth for the grid |
| reference `ctx%ref` (z_bed, H_ice) | `[CF input]` file | the adapter writes `<instance>_cism_init.nc` (x1, y1, topg, thck) in the run folder at init |
| `smb` kg m⁻² yr⁻¹ | `climate%smb` mm w.e. yr⁻¹ | none (`smb_input_units = mm w.e.`) |
| `T_srf` K | `climate%artm` °C | − 273.15 |
| `bmb_shlf` kg m⁻² yr⁻¹, + = gain | `bmlt_float_external` m ice yr⁻¹, + = melt | −bmb / ρ_i(CISM); `whichbmlt_float = file` |
| `Q_geo` W m⁻² (optional) | `bheatflx`, + down | sign flip |
| `tf_shlf` K (optional, later) | `thermal_forcing` | phase 5 `shelf.tf_shlf → ice` |
| `z_bed`, `z_sl` | `topg`, `eus` | fold (decision 11): `eus = bsl`, `topg = z_bed − (z_sl − bsl)` |
| exports `z_bed`, `z_srf` | `topg`, `usrf` | un-fold: `+ (z_sl − bsl)` |
| `H_ice`, `f_grnd`, `f_ice` | `thck`, `f_ground_cell`, `thck > 0` | — |
| `dHidt`, `smb`, `bmb`, `cmb`, `mb_net` (MEAN) | `cism_get_fluxes` | × ρ_i(CISM); `cmb` = −(calving + removal) |
| `M_ice` | Σ thck · cell_area · ρ_i | Gt |

Bindings:

- `init`: read the instance group (`config`, `dt_cism`, `output`), build the
  overrides (grid, `[time] tstart dt`, `[CF input]` = the init file, `[CF output]`
  names prefixed with the instance, or none), `cism_api_mpi_init` on the first
  instance, write the init file, `cism_init`. `caps%has_flotation` through
  `cism_flotation`.
- `prepare`: imports → `cism_set_forcing`, `cism_set_bed` (as the Yelmo adapter's
  tick check).
- `update(st)`: `cism_run(st%t1)`; exports. `st%dt` must be a multiple of
  `dt_cism` (checked at init with a named stop).
- `init_state`: `PASS_INIT` exports; `PASS_GEOMETRY` `cism_set_bed` +
  `cism_diagnose` + geometry exports; `PASS_RESTART` the same on the restored
  imports.
- `restart_write(dir, t)`: `cism_write_restart(dir/<instance>_cism_restart.nc)`.
  `restart_read(dir, t)`: `cism_end`, then `cism_init(..., restart_file=)`: the
  core calls `init` before `restart_read`, and CISM can only start from a file,
  so the cold init is replaced (one extra init, cheap next to a run).
- `write_output(stream="cism")`: `cism_write_output` (CISM's own files at the
  kryos output times); other streams: the default writer.
- `end`: `cism_end`; `cism_api_mpi_end` after the last instance.

Par file: an instance group with `backend = "cism"`, `config = "par/cism/<grid>.config"`
(physics options only; grid, time and file names come from kryos), `dt_cism`. (Since section 10:
`config = "par/cism/base.config"` and per-domain groups `&<cism_groups>_<section>`.)

## 5. Build

- CISM: `builds/levante-intel/levante-intel-cmake.sh` (and an albedo one) in the
  fork; `cism_api` added to the library sources.
- kryos `config/common.mk`, `cism=1`: `-I$(CISM)/builds/<machine>/fortran_mod_files`,
  `$(CISM)/builds/<machine>/lib/libglimmercismfortran.a`, the MPI link line
  (`mpif90 --showme:link` with `OMPI_FC=ifx`) and MKL; remove the `$(error ...)`.
  A sibling checkout `CISM` as for the other backends (configme manifest).
- Every kryos build with `cism=1` links MPI; `kryos.x` is started with
  `srun -n 1` (as now). OpenMP in kryos is unaffected.

## 6. Commits and gates

CISM fork, branch `kryos-api` from `trough`:

1. builds: Levante (and albedo) scripts.
2. glissade: `glissade_update_topg_derived` (results unchanged: dome and an
   isostasy test bit for bit).
3. `cism_api` + `cism_api_test`. Gate A: API dome == `cism_driver` dome bit
   for bit; restart round trip exact.

kryos, branch `ice-cism`:

4. build switch `cism=1`, stub, factory entry.
5. `kryos_ice_cism` + `par/kryos_Greenland_cism.nml` + `par/cism/GRL-16KM.config`.
   Gate B: GRL-16KM, `surface = data`, 1 kyr: runs, mass budget closes
   (Σ mb_net = ΔM_ice), chunk == cont. Gate C: ANT-32KM with `shelf` bmb.
6. docs: `docs/backend-cism.md`.

## 7. Risks

- Fatal errors in CISM end in `mpi_abort` or a bare `stop` (14 left); no error
  return to kryos. Same as Yelmo in practice.
- Module globals (communicator, model registry max 8, log unit, year length):
  fine for NH + ANT + PAT in one process; all instances share one rank.
- One rank only: CISM in kryos is serial. Fine at 16–32 km; ANT-8KM DIVA will be
  slow. MPI-parallel CISM inside kryos (distributing kryos fields) is out of scope.
- `trough` moves fast (247 commits in a week); pin the commit in the configme
  manifest and rerun Gate A on every bump.

## 8. Decisions (2026-12-03)

Decided: 1 `trough`; 2 the CISM fork; 3 **changed**: a CISM patch for initial fields in memory
(no generated input file); 4 `eus = 0`, `topg = z_bed − z_sl` now, `bsl` when the wiring row
exists; 5 the stream `cism`; 6 MPI in every `cism=1` build. The questions as asked:

1. **Base branch:** build on `trough` (recommended: it is where CISM is going
   and glissade's own types make the API simpler) or on `main` (ESCOMP release)?
2. **Where `cism_api` lives:** CISM fork (recommended) or kryos?
3. **Initial state:** adapter writes a CISM input file from the core's reference
   (recommended, no CISM change) or a CISM patch for in-memory initial fields?
4. **Sea level:** the fold needs a scalar `bsl` in the ice imports (new wiring
   row from the globe). Alternative: `eus = 0`, `topg = z_bed − z_sl`, same
   dynamics (only ∇z_sl enters the driving stress) but larger shifts in CISM's
   own files. Recommendation: `eus = 0` now, `bsl` when the wiring row exists.
5. **CISM's own output:** a kryos stream `cism` that writes CISM's files at
   kryos output times (recommended), or no CISM output at all.
6. **MPI in every `cism=1` build:** acceptable?

## 9. As built

CISM fork, branch `kryos-api` (from `trough` c3e71652):

1. `builds/levante-intel/`: modules and CMake script (ifx 2023.2 via OpenMPI 5.0.8's `mpif90`, MKL).
2. `glissade_update_topg_derived` / `glissade_topg_halo` (results unchanged).
3. `glimmer_ncio`: a file opened with `nc%restartfile` is a restart input whatever its name
   (before: only `.restart.` or `.r.` in the name).
4. `glissade_input_type`: optional argument of `glissade_initialise`; `x1, y1, topg, thck, artm, smb,
   bheatflx` replace the input file's fields, mapped as `distributed_get_var` does
   (`glissade_global_to_local`), so a start from memory equals one from the file bit for bit.
5. `cism_api` (`cism_process_init/end`, `cism_init`, `cism_set_forcing`, `cism_set_bed`, `cism_run`,
   `cism_diagnose`, `cism_get_state`, `cism_get_fluxes`, `cism_write_output`, `cism_write_restart`,
   `cism_end`); `cism_t%model` allocatable so an instance can be ended and started again in one
   process; `cism_t%rhoi, rhoo`. No `cism_flotation`: the adapter's binary rule with these densities.
   `cism_api_test` and `tests/cism_api/run_tests.sh`.
6. `cism_end` closes CISM's output files without a write (before, `glissade_finalise` wrote the
   records still due, which the host had not asked for).
7. `glissade_nc_custom`: the coordinates a host gives in memory go into CISM's output and restart
   files. Before, a start without an input file wrote 0-based axes, so a continuation ran on other
   coordinates than the uninterrupted run (the velocity solve differed at round-off; Gate B).
8. `builds/albedo-intel/`: ifx 2024.0 through Intel MPI 2021.6 (OpenMPI 4.1.3 breaks the periodic
   halo update: the dome stops at its first step, with ifx and ifort, at -O0 and -O2).
9. Tests: `cism_api_test` modes `after`, `contbc`, `write` and `CISM_API_TEST_TREND` (the restart
   cases kryos makes: a restart after a cold instance, with the setters every step, written in the
   middle of a run); `nccmp.py --common-times`.

Gate A (Levante and albedo, dome DIVA, 10 yr, `tests/cism_api/run_tests.sh`): PASS. API == `cism_driver` bit for
bit (21 variables); the same with the forcing and the bed set every step; restart at 5 yr continued in
a new process and in the same process (`cism_end`, `cism_init(restart_file)`), bit for bit.

kryos, branch `ice-cism`: `cism=1` in `config/common.mk` (`CISM_BUILD`, `CISM_MPIFC`, `CISM_MPILIBS`,
`CISM_BLAS` with the MKL rpath), `kryos_ice_cism` and its stub, the factory entry, `[ice_cism]` in
`input/kryos_defaults.nml`, `par/kryos_Greenland_cism.nml`, `par/cism/GRL-16KM.config`.
Differences from section 4: the initial fields go in memory (decision 3); at `PASS_STATE` CISM is
started again from the current thickness with the prepared boundary (temperature initialised from
`artm` and `bheatflx`); `out_cism`'s variables are `cism_vars`.
`par/cism/GRL-16KM.config` sets `global_bc = no_ice`: the grid's edge has ice (Ellesmere Island),
and with `outflow` the velocities on the edge are not in CISM's restart file, so a continuation is
not exact. `CISM_MPILIBS` (`config/common.mk`) takes the MPI link line from OpenMPI or Intel MPI.

Decision (2026-12-03, 2b): the ice CISM removes at the grid's edge (`no_ice`) is in no flux and stays
so; no new Glissade fields to track it. `smb + bmb + cmb` misses it, `mb_net` and `M_ice` hold it
(Limits in [backend-cism.md](../backend-cism.md)). Changes to CISM stay surgical, in `cism_api`
where possible.

Gate B (GRL-16KM, 1 kyr, restart bundle at 500 yr; Levante `kryos-work/cism-smoke/gateB.sh`, albedo
the same on scratch): see the gate log entry.

Gate C (ANT-32KM with ice shelves, sub-shelf melt `bmb_shlf` from `marine_shelf` on ANT-16KM, 1 kyr,
restart bundle at 500 yr; `par/kryos_Antarctica_cism.nml`, `par/cism/ANT-32KM.config`; Levante
`kryos-work/cism-smoke/gateC.sh`, albedo the same on scratch): see the gate log entry. The config
is a technical setup, not a calibrated one: calving front held at its initial position (`grid_mask`),
Schoof friction with a Coulomb coefficient by bed elevation (0.05 at −700 m to 0.5 at +500 m),
`global_bc = no_ice`. Floating ice needed three settings, none in the adapter:
`calve_at_startup` (the regridded topography leaves thin floating patches with no grounded ice to
hold them; the first velocity solve is singular there, CFL abort at t = 0);
`accelerated_picard` with `relative_l2norm` (with CISM's absolute target, hard-coded at 10⁻⁴, 41 of
42 velocity solves stopped at `nonlinear_maxiters`; sliding law not the cause); and
`grounding_line_bmlt = floating_fraction` (the default zeroes melt in partly grounded cells).
The check of the melt exchange is pointwise: CISM weights the melt with `f_ground_cell` of the
geometry at the start of its last step, while its output holds the geometry at the end, so sums
over floating ice do not close from the output files.

## 10. CISM parameters

Status 2026-12-04: **decided, B**, with a shared base config and CISM's strict check (below).

Before, each ice instance named one CISM config file (`par/cism/ANT-32KM.config`,
`par/cism/GRL-16KM.config`); kryos set grid, time and output in memory, the file the physics.
`runme` copies `par/cism` into the run folder (`dir-special`), but `-p` and ensemble sampling did
not reach CISM's options: runme reads namelist, TOML, JSON and `.jl`, with one level of groups
(`group.name`), and CISM's `[section] key = value` files are none of these. A variant was a new
config file.

The question was where per-domain CISM parameters live, given that Yelmo's sit in namelist groups
per domain (`&ice_ant` names `yelmo = "yelmo_ant"`, which names `ytill_ant`, ...) while CISM had one
file per domain:

- **A. runme reads CISM's format** (a new file type). `-p` and sampling would work on the file,
  but two CISM instances (NH and ANT) have the same sections, which collide in runme's flat
  namespace without a per-file prefix.
- **B. Namelist groups in the kryos par file** (e.g. `&cism_ant_basal_physics`), which the adapter
  writes into CISM's config in memory before `cism_init`, as it does for grid, time and output.
  runme needs no change; groups are per domain; no change to CISM's core. Limits: CISM option
  names must be valid namelist names, and the adapter must know which options it passes.
- **C. A backend-agnostic set** of the calibrated parameters (friction law and coefficients,
  enhancement, calving, melt scaling), mapped to Yelmo or CISM by each adapter. Only some map
  one to one (functional forms and units differ), so this is at most a small set on top of A or B.

Policy that constrains all three: the fork `fesmc/CISM` changes CISM as little as possible,
preferably only in `cism_api`, so that it follows upstream `trough`. Packaging is decided:
configme clones CISM (package `cism`, clone-only, `clone_policy = "prompt"`) at the commit the
kryos manifest pins; CISM builds with its own CMake scripts; Gate A reruns on every bump.

A runme file type for CISM's format (A) would be about 50 lines in runme, but `configparser` fails on
the repeated `[CF output]` sections and drops comments on writing, runme stages par files into the
run folder's root (so the `config` path changes), and a key held by several files is written into
all of them, so `basal_physics.coulomb_c_hi` would set ANT and GRL alike. A prefix per domain in one
CISM file (`[ant.basal_physics]`, filtered in `cism_api`) has two dots where runme expects
`group.name`. B needs no change in runme or in CISM's core.

As built (2026-12-04):

- `cism_api`: `cism_init(..., strict)`. With `strict`, a section or key of the config (file and
  host settings) that no code read is fatal, after `CheckSections` has logged each one. CISM's own
  `ConfigSetValue` (upstream `glimmer_config`) adds or replaces a key in memory; nothing else in
  CISM changed.
- Adapter: instance key `cism_groups` (prefix). Each group `&<prefix>_<section>` of the par file
  (found with `nml_group_names`, keys with `nml_group_keys`) becomes `cism_setting_t(section, key,
  value)`: quotes removed, commas as spaces, CISM parses the text. Order: config file, then the
  groups, then kryos' grid, time and `[CF output]`; a group that sets one of kryos' keys, or a
  `[CF ...]` section (spaces in the name), is fatal. The adapter calls `cism_init` with
  `strict = .true.` always.
- Par files: one `par/cism/base.config` for all instances; what differs between GRL-16KM and
  ANT-32KM (velocity solver, sliding law and coefficients, grounding-line melt, calving) is in
  `&cism_grl_*` and `&cism_ant_*`. Base + groups equal the former files key for key (only the
  title attribute of CISM's files changed); the check is in the gate log.

C (a backend-agnostic parameter set) is not built: only a few calibrated parameters map one to one
between Yelmo, CISM and the plastic backend (the comparison is in
[ice-parameters.md](ice-parameters.md)). Sub-shelf melt and the geothermal flux are already
backend-agnostic, as fields of the shelf and ghf components. What is shared across backends is the
regional basal-friction factor, as a field: planned in [ice-parameters.md](ice-parameters.md#plan-a-regional-friction-field-for-cism).
