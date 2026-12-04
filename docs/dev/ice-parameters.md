# Ice parameters across backends: Yelmo, CISM, plastic

Status 2026-12-04. Which calibrated ice parameters of the three ice backends correspond, and how
closely. Purpose: carry a calibration or a prior from one backend to another, and decide what kryos
should share between backends. Decided: no backend-agnostic parameter set (design of the CISM
backend, [section 10](cism-backend-design.md#10-cism-parameters)); each backend keeps its own
names (Yelmo's groups, CISM's sections through `&<cism_groups>_<section>`, `&ice_plastic`).

Sources: Yelmo `src/physics/basal_dragging.f90`, `src/yelmo_topography.f90`; CISM (fork
`fesmc/CISM`) `glissade/glissade_basal_physics.F90`, `glissade_setup.F90`, `glissade.F90`; plastic:
`[ice_plastic]` in `input/kryos_defaults.nml`. "Same form" means the same equation, checked in the
code or its comments; parameter values still differ in meaning where the inputs differ (N_eff,
staggering, bed reference).

## Already shared: fields, not parameters

Sub-shelf melt and the geothermal heat flux are kryos components (`&shelf_<dom>` with
`marine_shelf`, `&ghf_<dom>`) that deliver fields to whichever ice backend runs: CISM takes them
with `bmlt_float_method = file` and `geothermal_method = file`. Their parameters (e.g.
`gamma_quad_nl`, the heat-flux product) are backend-agnostic already.

## Basal friction

The common quantity is the **Coulomb coefficient**: τ_b → c N_eff at high sliding speed in Yelmo
(regularised Coulomb), CISM (Zoet–Iverson, Schoof, pseudo-plastic) and the plastic backend (τ_b =
c_f λ N_eff, a yield stress).

| | Yelmo | CISM | plastic | match |
|---|---|---|---|---|
| regularised Coulomb | `ydyn.beta_method = 3`: τ = c_bed (u/(u + u0))^q, c_bed = cf N | `sliding_law = zoet_iverson`: τ = C_c N (u/(u + u_t))^(1/m) | — | same form: q = 1/`powerlaw_m`, `beta_u0` = `zoet_iverson_ut`, cf = `coulomb_c` |
| power-plastic | `beta_method = 2`: τ = c_bed (u/u0)^q (Bueler & van Pelt 2015) | `pseudo_plastic`: τ = N `coulomb_c` (u/u0)^q (PISM) | — | same form: `beta_q` = `pseudo_plastic_q`, `beta_u0` = `pseudo_plastic_u0` |
| Schoof | — | `schoof`: τ = τ_p τ_c / (τ_p^n + τ_c^n)^(1/n), τ_p = C_p u^(1/m), τ_c = C_c N | — | none (ANT-32KM uses it) |
| plastic yield | regularised Coulomb at u ≫ u0 | any Coulomb law at u ≫ u_t | τ_b = c_f λ N_eff | the limit only |
| coefficient as an angle | `ytill.is_angle`: c_bed = tan(cf) N | `pseudo_plastic_phimin/phimax` (deg) | — | same idea |

**Bed-elevation ramp** (four numbers each, different interpolation and bed reference):

| | Yelmo `ytill.scale_zb = 1` | CISM `elevation_based_coulomb_c` | plastic `taub_lam_min, taub_zb0, taub_zb1` |
|---|---|---|---|
| form | cf = cf_ref λ, λ linear 0 → 1 from `z0` to `z1`, floor `cf_min`; averaged over `n_sd` samples of the bed's sub-grid spread | log10 C linear from `coulomb_c_lo` (bed ≤ `coulomb_c_bed_lo`) to `coulomb_c_hi` (bed ≥ `coulomb_c_bed_hi`) | λ linear from `taub_lam_min` (bed ≤ zb0) to 1 (bed ≥ zb1) |
| bed | z_bed, present sea level | topg − eus (= z_bed − z_sl in kryos: moves with sea level) | z_bed − z_sl, or fixed from a file (`taub_lambda_bed`) |

Approximate only: between 0.05 and 0.5, a log-linear ramp is 2√10/11 ≈ 0.57 times a linear one at
mid-ramp; and Yelmo's ramp starts at 0 (floored at `cf_min`), not at a low value.

**Regional factor:** Yelmo `till_cf` (kryos adapter: `cf_ref` per basin or region,
`kryos_ice_yelmo.f90`), plastic `taub_cf_file` (c_f per region). CISM: none in use (plan below).

**Effective pressure:**

| Yelmo `yhyd.bkt_N_closure` | CISM `effecpress_method` | plastic | match |
|---|---|---|---|
| 1 OVERBURDEN | `overburden` | — | same |
| 2 MARINE (`marine_p`, Leguy et al. 2014) | `p_ocean_penetration` (with any method) | N = ρ_i g H max((1 − H_f/H)^p, δ) (`taub_p`, `taub_delta`) | same reference; formulas not compared line by line; plastic adds the floor δ |
| 3 TILL (`till_N0, delta, e0, Cc`, Bueler & van Pelt 2015) | `bwat_bvp` (`N_0`, `effecpress_delta`, BvP Eq. 23) | — | same reference; the till water comes from different hydrology (Yelmo's bucket, CISM's `bwat`) |
| 0 CONST, 4 TWO_VALUE | `constant` (CONST only) | — | partly |
| — | `bpmp`, `bwat`, `cavity_sheet` | — | none |

## Flow enhancement

| Yelmo `ymat` | CISM `[flow_law]` | match |
|---|---|---|
| `enh_shlf` | `flow_factor_float` | same (factor on the rate factor of floating ice) |
| `enh_shear`, `enh_stream` (`enh_method` by flow regime) | `flow_factor_ground` (one factor) | same only if `enh_shear = enh_stream` (`enh_method = "simple"`) |

## Calving

| Yelmo `ycalv.calv_flt_method` | CISM `calving_law` | match |
|---|---|---|
| `kill` (all floating ice) | `float_zero` | same |
| `threshold` (`Hc_ref_flt`, rate over `calv_tau`) | `thck_threshold` (`calving_thck_threshold`, `calving_timescale`) | approximate (Yelmo on a level set, CISM on cells) |
| `eigen` (`k2`, `w2`) | `eigencalving` (`eigencalving_const`) | approximate (units and the second eigenvalue's weight differ) |
| `vm-l19`, `vm-m16` (von Mises) | `stress` (`stress_threshold`) | approximate |
| `equil` (rate = −velocity: front fixed) | `grid_mask` (no advance beyond the initial front; retreat allowed) | purpose only |
| `calv_grnd_method` | — | none |

## What is worth sharing

Not a parameter dictionary: few calibrated parameters map one to one, the priors differ by
backend, and a third vocabulary would hide what each one means. Two small things are worth it:

1. This table, kept up to date when a backend's friction or calving options change.
2. The **regional friction factor as a field**: a factor on τ_b per region (the plastic backend's
   c_f, Yelmo's `till_cf`), applied by each adapter to its own coefficient. For Yelmo's
   regularised Coulomb and the plastic backend a factor on cf is a factor on τ_b. CISM lacks it.

## Plan: a regional friction field for CISM

Not built. CISM has a spatial factor already: `c_space_factor` (`use_c_space_factor = .true.`),
read from an input file at initialisation and multiplied into β for `sliding_law = coulomb` and
`schoof` (`glissade_basal_physics.F90`: "TODO: Replace c_space_factor with a spatially varying
coulomb_c field"). For Schoof a factor on β is a factor on τ_b, the same meaning as Yelmo's and the
plastic backend's regional factors.

1. `cism_api`: a setter `cism_set_friction_factor(cism, c_space_factor)` (global array, like the
   other setters) that sets `model%basal_physics%c_space_factor` and its staggered copy, as
   `glissade.F90` does at initialisation (about 20 lines, `cism_api` only). To check first: that
   CISM keeps a field set in memory (nothing reads `c_space_factor` again after initialisation)
   and that it is in CISM's restart file or set again after `restart_read`.
2. Adapter: a kryos-level table per region (as `till_cf` for Yelmo: `ids`, `codes`, `factor`) or a
   field from a file; the region map from the regions component. Set at `init` and after
   `restart_read`.
3. For `zoet_iverson` and `pseudo_plastic` (no `c_space_factor`): a `coulomb_c` field instead, with
   `coulomb_c_method = file` and the elevation ramp computed by kryos. That needs `coulomb_c` in
   `glissade_input_type` (fork code, outside `cism_api`): decide when a run needs those laws.
4. Check: a factor of 1 everywhere is bit for bit with no factor; a factor of 2 in one region
   doubles τ_b there at fixed velocity (one diagnostic solve).
