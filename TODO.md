## Process

- The physics method is settled in the issue before any code is written.
- Reviews mark what blocks the merge; everything else goes to a follow-up issue.
- Tests stay proportionate to the change.

The stalled-PR cleanup is done (2026-12-18): [#326], [#311], [#352] (replacing
[#303]) and [#329] are merged. Their follow-ups are tracked as issues and listed
in the sections below.

## Research (deferred)

- [ ] **Step-exact LET scoring.** The point-deposit DLET/TLET ([#227], [#352])
  is exact for a full stop, but the step scorer still uses a midpoint rule,
  LET = S(e_mid)·ρ, so DLET depends on the step length, most near the Bragg
  peak. Generalisation:
  - Build a cumulative G(e) = ∫ S de table per material and projectile at
    material compile time, next to the CSDA range, with the √e (LSS) tail
    below `emin`. Here e is the energy per nucleon, S the mass stopping power,
    and ΔE = A·(e_in − e_out) the total energy lost in the step.
  - Since dE = A·de, per step book DLET as (ρ·A·[G(e_in) − G(e_out)], ΔE) and
    TLET as (ΔE, l). Both are exact for any step length; a full stop of a ¹²C
    ion reproduces DLET = 2S₀/3·ρ from [#352].
  - The point deposit becomes the case e_out = 0, which removes its special
    code and the "cutoff above `emin`" limitation in
    `docs/physics/let-averaging.md`.

  Settle in an issue first:
  - the weight: mean (CSDA) loss or the straggled deposit;
  - unrestricted or restricted (δ-ray) LET;
  - which particles count (primaries, all charged particles, fragments);
  - how a `Settings` medium/density override maps onto G(e).

  Validation: a step-size scan in which the midpoint DLET drifts and the new
  one does not (proton and carbon SOBPs in water).

  Relevant beyond OSH: the method needs only S(e) tables, so it carries over
  to a TOPAS extension scorer (G(e) from `G4EmCalculator`, booked from pre-
  and post-step kinetic energies). Geant4/TOPAS LET scoring has documented
  step-size and end-of-range sensitivity (Granville & Sawakuchi 2015;
  Cortés-Giraldo & Carabe 2015, both PMB). Keep the OSH kernel as small,
  dependency-free functions so it can be shared, and write it up as a methods
  note once OSH and TOPAS agree.

## Near-Term API / Architecture

- [ ] Revisit remaining path/file metadata in public cold workspaces
  (`wdir`, `fname`, and similar fields should disappear as app-owned path
  handling is cleaned up)
- [ ] Add result merge API for embarrassingly parallel runs ([#230])
- [x] Add chunked / partial run control (run in batches, inspect partial
  results, save explicitly) — batch-aware checkpoint scheduler ([#195]/[#207]) plus
  periodic/on-demand family-exact dumps ([#193]). The per-worker *merge* step is
  still open (tracked in [#161]).
- [ ] Finish naming consistency: remaining stale "prepare" wording in
  messages/comments

## Beam

- [ ] Add ridge-modulator / ripple-filter support ([#42])
- [ ] Add MCPL phase-space import ([#41])
- [ ] Add EXTSPEC support
- [ ] Add parlev support

## Material

- [ ] Refresh material data with ICRU90 density / stopping-power /
      mean-excitation updates
- [ ] Derive number densities and electron densities
- [ ] Build optical-depth / nuclear target-sampling tables per material
- [ ] Support lazy extension of material/projectile runtime tables at batch
      boundaries
- [ ] Add batch/SIMD lookup helpers for stopping power and CSDA range
- [ ] Warn when a `LOADDEDX` curve does not reach `emin` ([#356])

## Geometry / GEMCA

- [ ] Add AVX2 batch path for `eval_distance` /
      `osh_gemca_runtime_get_distance_batch`
- [ ] Flatten `insns_flat[]` + `insn_begin[]` in GEMCA runtime to remove
      per-zone heap-pointer layout
- [ ] Rename the remaining voxel distance helper to reflect its role as a
      geometry/runtime current-voxel boundary query

## Transport

- [x] Vavilov + Landau energy straggling (STRAGG 2, [#190]) — branch
      `190-physics-add-vavilov-and-landau-straggling`.  DONE: clean-room fit to
      the exact Vavilov (1957) distribution + universal Landau; pole-free
      polynomial+Chebyshev inverse-CDF evaluators; κ-dispatch (Gaussian ≥10 /
      Vavilov / Landau <0.01) wired into ion step.  Validated vs SH12A: distal
      80–20% fluence falloff width 0.4522 vs 0.4533 cm (0.2%); DLET at matched
      fluence within ~2%.  STRAGG 0/1 byte-identical.  No GEANT3/Thomsen numbers.
- [x] STRAGG 2 mean preservation ([#344]) — Landau and Vavilov subtract their
      sampler means ⟨λ⟩, integrated in double precision by `tools/vavilov_fit`.
      The Vavilov runtime's single-precision transform leaves a residual of about
      10⁻⁷ ξ before exit-energy clipping. Subtracting the analytic λ̄ previously
      biased the Landau branch (κ < 0.01) by up to +2.7 ξ.
      Stopgap: the Landau loss peak is shifted by (λ̄ − ⟨λ⟩_Landau)·ξ (−1.7 ξ at
      κ = 0.0099); to be replaced by a κ-truncated Landau (u → u·u_max(κ, β²)).
- [x] Vavilov κ-band gaps ([#343]) — λ was independent of κ for κ ∈ (0.072,
      0.1) and (0.72, 1.0) (centring offset |⟨λ⟩ − λ̄| ≈ 0.34 there).  Now five
      κ-bands share their boundary nodes and are fitted jointly with exact
      continuity constraints; worst fixture |Δλ| 0.20 → 0.13 (gap κ included),
      unit tests for continuity at every band edge.
- [ ] Profile STRAGG 2 Vavilov overhead on the straggling benchmark ([#211]); current
      20k-history timing is still ~2x faster than SH12A, but OSH's relative
      STRAGG 2 cost over STRAGG 0 is larger.  Check
      `osh_physics_strag_vavilov_lambda()` for cheap wins before broader
      transport refactors.
- [ ] Urban energy-loss fluctuation (STRAGG 3, reserved) — needs δ-ray cut +
      restricted stopping power; tied to future delta-electron transport
- [ ] Nuclear fragmentation — secondary particle transport (SMM, Bondorf et al.) ([#176])
- [ ] Batch ion-step phases around runtime lookup hot spots

## Neutron Transport ([#154], merged via branch 154-neutron-transport-minimal-model)

Fast-neutron transport is implemented as a condensed model.  Neutrons produced
by abrasion and Fermi break-up are banked in the neutron pool and drained by
`osh_transport_neutron_run()` between ion dispatches.

### What is implemented

- **Tier-1 cross sections**: condensed JEFF-4.0 PENDF0K tables (31-point irregular
  grid, 1 meV–20 MeV) in `osh_neutron_xsec_data.h` for 35 nuclides covering
  tissue, air, bone, detectors, and shielding materials.
  Condensing automated by `tools/condense_neutron_xsec.py`.
- **Tier-2 fallback**: Tripathi `σ_R` + geometric `σ_el` for any (Z,A) not in Tier-1.
- **Neutron pool**: full SoA (pos, dir, energy, weight, prim_idx, gen, RNG stream).
  Capacity = 4 × wavefront width, at least 1024, so `--pool-capacity` scales it;
  drained in wavefront batches sized to the geometry-scratch buffer.
- **Transport loop**: GEMCA boundary distances, free-path sampling, reaction dispatch.
- **Reaction channels**: elastic (isotropic CM; n-p recoil proton returned),
  `(n,γ)` capture, `(n,p)`/`(n,α)` two-body, compound nucleus → Fermi break-up
  or heavy-A sink.
- **Natural element isotope expansion**: A=0 material entries expanded to all
  naturally occurring isotopes with abundance-weighted number densities at
  nuclear-handler compile time.
- **Family scheduler integration**: ion dispatches fill the neutron pool; the
  scheduler sizes each dispatch from a projected neutron budget and drains the
  pool whenever the next one would not fit ([#315]).

### Open items

- [ ] Charged secondaries from neutron reactions (n,p)/(n,α) fed back into the
      ion transport family (currently deposited locally)
- [ ] Local neutron energy deposits scored (point-deposit scoring path)
- [x] Neutron pool overflow ([#315]): the pool had nstat slots and dropped
      neutrons silently above ~1 neutron per primary.  Ion dispatches are now
      sized from a projected neutron budget (`osh_transport_ion_dispatch_size()`),
      and a drop that still happens is a WARN plus the `neutrons_dropped`
      profile counter
- [ ] Thermal neutrons, stage 1: free-gas target motion ([#350]); [#178] was
      the 0 K model
- [ ] Validation: compare neutron fluence to FLUKA or TOPAS reference for
      130 MeV protons on water

### Separate issues (not in this branch)

- Neutron kerma scorer (fluence × kerma factor, like sh12A) — a scorer, not
  transport; independent of the above
- U-235/238 fission kinematics

## Scoring

- [ ] Alanine detector response
- [ ] MCPL follow-ups: variance/replicas ([#331]), streaming to disk ([#353]),
      upstream-reader CI ([#357])
- [ ] Naming and convention roadmap for plane (surface) scorers ([#354])

## CT / Voxel / RTDOSE Workflow

Open:
- [ ] DOSE scoring with per-voxel density weighting for CT geometries (current
      implementation uses `st->rho` = transport zone density; CT voxel-level
      density correction requires per-voxel rho lookup in the scorer)
- [ ] Add axis-permuted row-major voxel layouts once index contract is settled
- [ ] Prefer mass-normalised transport tables so local density scaling is cheap

## Validation / Tests

- [ ] Add a validate-mode integration test path for the current executable flow
- [ ] Improve validation diagnostics with file/line propagation from parsers
- [ ] Add more direct API tests for data-only setters
  (`osh_material_dedx_set`, `osh_beam_spots_set`)

## Packaging / Install

- [ ] Decide whether the public library ships as static-only, shared-only, or both
- [ ] Install public library targets and headers under `include/openshieldhit/`
- [ ] Keep internal headers and the internal CLI parser non-installed

## Cleanup / Follow-Up

- [ ] Revisit data-module structure (`material/`, `particle/`, embedded tables)
- [ ] Rename `struct ray` to `struct ray_v` throughout

## DICOM Study Recalculator (future app, RTPLAN support [#92])

A dedicated `apps/osh_dicom_study` (name TBD) will handle full-plan DICOM
recalculation without the file-parse overhead of `osh_sim`:

- Read CT + RTPLAN once; iterate over all beams/fields in RTPLAN.
- For each field: extract isocenter position and gantry/couch angle from
  RTPLAN, populate `beam_workspace` + geometry cold structs directly — no
  geo.dat / beam.dat round-trip.
- Spin up one `osh_sim` instance per field; merge dose results.

Positioning in `osh_sim` (manual / current design):
- The `DCM` card in geo.dat carries `gantry_deg couch_deg tx_cm ty_cm tz_cm`.
- `tx/ty/tz` should be set to `−isocenter_PCS [cm]` so that the DICOM
  isocenter maps to universe origin.
- The caller computes these from RTPLAN manually (or the future recalculator
  derives them automatically).
- This is intentional: `osh_sim` is a generic transport engine; RTPLAN
  semantics belong in the higher-level recalculator app.

## Notes

- Core modules must not parse files or own input-format-specific I/O.
- Diagnostics are caller-owned via borrowed `osh_diag_sink` instances.
- App code may parse any format it wants, then populate the public cold structs
  through data-only APIs.
- Cold workspaces are the stable user-facing model; runtime structs are derived
  compile products used by simulation and transport.

<!-- Issue / PR references (reference-style links; render as clickable #nnn on GitHub). -->
[#41]: https://github.com/openshieldhit/openshieldhit/issues/41
[#42]: https://github.com/openshieldhit/openshieldhit/issues/42
[#92]: https://github.com/openshieldhit/openshieldhit/issues/92
[#154]: https://github.com/openshieldhit/openshieldhit/issues/154
[#161]: https://github.com/openshieldhit/openshieldhit/issues/161
[#176]: https://github.com/openshieldhit/openshieldhit/issues/176
[#178]: https://github.com/openshieldhit/openshieldhit/issues/178
[#190]: https://github.com/openshieldhit/openshieldhit/issues/190
[#193]: https://github.com/openshieldhit/openshieldhit/issues/193
[#195]: https://github.com/openshieldhit/openshieldhit/issues/195
[#207]: https://github.com/openshieldhit/openshieldhit/pull/207
[#211]: https://github.com/openshieldhit/openshieldhit/issues/211
[#343]: https://github.com/openshieldhit/openshieldhit/issues/343
[#344]: https://github.com/openshieldhit/openshieldhit/issues/344
[#230]: https://github.com/openshieldhit/openshieldhit/issues/230
[#227]: https://github.com/openshieldhit/openshieldhit/issues/227
[#303]: https://github.com/openshieldhit/openshieldhit/pull/303
[#308]: https://github.com/openshieldhit/openshieldhit/issues/308
[#311]: https://github.com/openshieldhit/openshieldhit/pull/311
[#325]: https://github.com/openshieldhit/openshieldhit/issues/325
[#326]: https://github.com/openshieldhit/openshieldhit/pull/326
[#328]: https://github.com/openshieldhit/openshieldhit/issues/328
[#329]: https://github.com/openshieldhit/openshieldhit/pull/329
[#350]: https://github.com/openshieldhit/openshieldhit/issues/350
[#351]: https://github.com/openshieldhit/openshieldhit/issues/351
[#352]: https://github.com/openshieldhit/openshieldhit/pull/352
[#353]: https://github.com/openshieldhit/openshieldhit/issues/353
[#354]: https://github.com/openshieldhit/openshieldhit/issues/354
[#315]: https://github.com/openshieldhit/openshieldhit/issues/315
[#331]: https://github.com/openshieldhit/openshieldhit/issues/331
[#356]: https://github.com/openshieldhit/openshieldhit/issues/356
[#357]: https://github.com/openshieldhit/openshieldhit/issues/357
