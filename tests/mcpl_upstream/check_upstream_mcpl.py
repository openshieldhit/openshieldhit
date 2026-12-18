"""Read an OpenShieldHIT MCPL file back with upstream mcpl (#357).

Test-only: CI installs ``mcpl`` from PyPI to run this script. Nothing in the
build links or bundles it. The unit tests read our MCPL files with a small
reader of their own, which only checks that writer and reader agree on our
reading of the format; this script checks the file against the upstream one.

Usage::

    python check_upstream_mcpl.py FILE NSTAT

FILE is the MCPL file written from ``tests/mcpl_upstream/`` and NSTAT the
primary count the run used (``-n``). Exits non-zero and names every failed
check if the file does not open or any check fails.
"""

import argparse
import sys

import mcpl
import numpy as np


# The physical non-ion particles of src/particle/osh_particle_pdg.h. Left out on
# purpose: the sentinels OSH_PART_PDG_NONE (81) and OSH_PART_PDG_INVALID (100),
# which must never reach a file. Keep in step with that header.
ELEMENTARY_PDG = {
    2212, -2212,  # proton, antiproton
    2112, -2112,  # neutron, antineutron
    211, -211, 111,  # pions
    321, -321, 311, 130,  # kaons
    22,  # gamma
    11, -11,  # electron, positron
    13, -13,  # muons
    12, -12, 14, -14,  # neutrinos
}  # fmt: skip


def is_nucleus_pdg(code):
    """Return True for a PDG ion code 100ZZZAAA0 with 1 <= Z <= A and A >= 2.

    A = 1 is excluded: OpenShieldHIT converts the proton and neutron ion codes
    (1000010010, 1000000010) to 2212 and 2112, so they must not appear.
    """
    if code < 1000000000 or code > 1009999990:
        return False
    z = (code // 10000) % 1000
    a = (code // 10) % 1000
    return code % 10 == 0 and 1 <= z <= a and a >= 2


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("file", help="MCPL file to check")
    parser.add_argument("nstat", type=int, help="number of primaries the run used (-n)")
    args = parser.parse_args()

    failures = []

    def check(ok, what):
        print(("ok    " if ok else "FAIL  ") + what)
        if not ok:
            failures.append(what)

    f = mcpl.MCPLFile(args.file)
    print(f"{args.file}: MCPL-{f.version}, {f.nparticles} particles, source '{f.sourcename}'")

    check(f.sourcename == "openshieldhit", "source name is 'openshieldhit'")
    check(f.nparticles > 0, "file holds particles")
    check(f.opt_userflags, "userflags are stored")
    check(not f.opt_singleprec, "double precision")
    check(f.stat_sum.get("nstat") == float(args.nstat), f"stat:sum:nstat == {args.nstat}")

    nread = 0
    max_unorm_err = 0.0
    min_ekin = np.inf
    min_weight = np.inf
    all_finite = True
    bad_pdg = set()
    primary_pdg = set()
    max_generation = 0
    for pb in f.particle_blocks:
        nread += len(pb)
        for column in (pb.x, pb.y, pb.z, pb.ux, pb.uy, pb.uz, pb.ekin, pb.weight):
            all_finite = all_finite and bool(np.all(np.isfinite(column)))
        # A NaN would vanish in Python's max()/min() (max(0.0, nan) == 0.0), so
        # a block with a non-finite value counts as the worst possible one.
        unorm_err = np.abs(np.sqrt(pb.ux**2 + pb.uy**2 + pb.uz**2) - 1.0)
        if np.all(np.isfinite(unorm_err)):
            max_unorm_err = max(max_unorm_err, float(np.max(unorm_err)))
        else:
            max_unorm_err = np.inf
        if np.all(np.isfinite(pb.ekin)):
            min_ekin = min(min_ekin, float(np.min(pb.ekin)))
        else:
            min_ekin = -np.inf
        if np.all(np.isfinite(pb.weight)):
            min_weight = min(min_weight, float(np.min(pb.weight)))
        else:
            min_weight = -np.inf
        for code in np.unique(pb.pdgcode).tolist():
            if code not in ELEMENTARY_PDG and not is_nucleus_pdg(code):
                bad_pdg.add(code)
        primary_pdg.update(np.unique(pb.pdgcode[pb.userflags == 0]).tolist())
        max_generation = max(max_generation, int(np.max(pb.userflags)))

    check(nread == f.nparticles, f"read all {f.nparticles} particles")
    check(max_unorm_err <= 1e-12, f"|u| == 1 within 1e-12 (max error {max_unorm_err:.3g})")
    check(min_ekin >= 0.0, f"ekin >= 0 (min {min_ekin:.6g} MeV)")
    check(min_weight > 0.0, f"weight > 0 (min {min_weight:.6g})")
    check(all_finite, "position, direction, ekin and weight are finite")
    check(not bad_pdg, f"PDG codes are known particles or nuclei (bad: {sorted(bad_pdg)})")
    check(primary_pdg == {2212}, f"primaries (userflags 0) are protons (found {sorted(primary_pdg)})")
    check(max_generation >= 1, f"secondaries recorded (max generation {max_generation})")

    if failures:
        print(f"{len(failures)} check(s) failed", file=sys.stderr)
        return 1
    print("all checks passed")
    return 0


if __name__ == "__main__":
    sys.exit(main())
