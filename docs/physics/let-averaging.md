# LET averaging for point deposits

This page explains how the dose- and track-averaged LET scorers (`DLET`, `TLET`)
treat energy that is deposited at a single point instead of along a transport
step (issue #227).

## Where point deposits come from

An ion is transported only above the ion cutoff, which is at least
`OSH_TRANSPORT_ION_EMIN_MEV_PER_U` = 25 keV/u. Two kinds of energy end up
deposited at a point:

- an ion that slows down to the cutoff deposits its remaining kinetic energy
  where it stops;
- a recoil or fragment born below the cutoff, for example a heavy recoil from a
  nuclear reaction, deposits its whole birth energy where it is born.

Both have a birth energy per nucleon e₀ ≤ 25 keV/u. That is at or below the floor
of the stopping-power tables, `emin` = 25 keV/u. In total energy this is below
25 keV for a proton, 0.1 MeV for an alpha, 0.3 MeV for carbon and 0.4 MeV for
oxygen.

A point deposit has no track length. Its LET contribution is that of the full
slowing-down from e₀ to rest, as a step-down to rest would book it.

## Step-down averages

Write S for the mass stopping power and ΔE = A·e₀ for the energy lost in the
stop. For a slowing-down path cut into steps i with energy loss ΔE_i and track
length l_i = ΔE_i / S_i:

- **Track-averaged LET** is the track-length-weighted mean of S:

  TLET = Σ S_i l_i / Σ l_i = ΔE / Σ l_i = ΔE / R

  This holds for any subdivision of the path, so TLET only needs the range R.

- **Dose-averaged LET** is the energy-weighted mean of S:

  DLET = Σ S_i ΔE_i / Σ ΔE_i = (1/ΔE) ∫ S dE

  ΔE / R would be wrong here: it is the harmonic mean of S, which is always
  lower.

Both are multiplied by the density ρ to give LET in MeV/cm.

## Closed forms below the table floor

Below `emin` the stopping power follows the LSS velocity-proportional form

S(e) = S_min · √(e / e_min),

where S_min is the first entry of the existing stopping-power column. This is the
same form the Bethe columns already use below their sewing point, which lies
above 25 keV/u for every ion (in water: 78 keV/u for protons, 96 for alphas, 211
for carbon, 275 for oxygen).

With S₀ = S_min · √(e₀ / e_min), the integrals are analytic:

| quantity | value |
|---|---|
| range | R = ∫ dE / S = 2·A·e₀ / S₀ |
| dose integral | ∫ S dE = (2/3)·A·e₀·S₀ |
| TLET | ΔE / R = S₀ / 2 |
| DLET | (1/ΔE) ∫ S dE = 2·S₀ / 3 |

For a general power law S ∝ e^q, TLET = (1−q)·S₀ and DLET = S₀ / (1+q).

A numerical step-down over the OSH Bethe + LSS water curve reproduces
0.500·S₀ and 0.667·S₀ to three digits for p, α, C and O.

Before this was in place, the birth-energy lookup was clamped at `emin`, so a
point deposit would have been booked with S(e_min) for both averages. That is too
high by a factor 1.5 (DLET) and 2.0 (TLET) at 25 keV/u, and by 3.4 and 4.5 at
5 keV/u.

## Isotopes need no correction

At a fixed energy per nucleon the stopping power depends only on the ion's
charge, so the per-Z columns are enough:

- the range scales with A (R = 2·A·e₀ / S₀);
- TLET = S₀/2 and DLET = 2S₀/3 do not depend on A at fixed e₀.

Within the OSH model this is exact. The Hubert effective charge depends only on
velocity, and in the LSS branch A cancels. What remains is second order: nuclear
stopping, which depends on mass but is not modelled and is not part of
electronic LET, and integer A against the real nuclear mass (about 0.1%).

## Where this lives in the code

The stopping-power model and the averaging are kept separate:

- **Material runtime:** `osh_material_runtime_stop_tail()` in
  `src/material/runtime/osh_material_runtime.h` returns S₀, R and ∫ S dE for a
  stop from e₀. Its comment is the one place where the √e tail is stated.
  `osh_material_runtime_sp_lookup()` is unchanged and keeps clamping at `emin`.
- **Point scorer:** `point_let()` in
  `src/scoring/runtime/osh_scoring_estimator_point.c` forms the averages and
  books them. DLET books (LET_D·de, de) and TLET books (de, de/LET_T), so an
  isolated deposit gives DLET = 2S₀/3·ρ and TLET = S₀/2·ρ. A page's `Settings`
  medium or density override is honoured as on the step path. A species without
  a stopping-power column is skipped for LET; its energy and dose still score.

## Limitations and follow-ups

- If the ion cutoff is ever raised above `emin`, a stopper's slowing-down path
  includes tabulated energies. Exact averages then need a cumulative
  G(e) = ∫ S de table built at material compile time next to `range_csda`, plus
  the same √e tail below `emin`. A cumulative trapezoid on the existing
  500-point grid reproduces both averages to within 2×10⁻⁴. Until then,
  `osh_material_runtime_stop_tail()` uses the tabulated S₀ with the √e shape
  above `emin`, which is an approximation.
- `LOADDEDX` curves that start above `emin` are held flat down to the grid
  floor, which makes S_min, and every tail value anchored on it, wrong. The
  material parser warns once per `LOADDEDX` card when this happens (#356);
  the numbers are unchanged.
