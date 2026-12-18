/*
 * MCPL phase-space writer (issue #328).
 *
 * Writes MCPL format version 3, implemented here from the published format
 * description: T. Kittelmann et al., "Monte Carlo Particle Lists: MCPL",
 * Comput. Phys. Commun. 218 (2017) 17-42, and https://mctools.github.io/mcpl/.
 * openshieldhit only writes MCPL, uncompressed, so this small writer replaces
 * the upstream library and its zlib dependency.
 *
 * File layout written here.  Every multi-byte value is little-endian, which the
 * header declares with the 'L' in its first 8 bytes; the writer produces the
 * same bytes on any host.
 *
 *   char[8]   "MCPL003L"   magic word, format version 3, little-endian
 *   uint64    number of particle records
 *   uint32    number of comments
 *   uint32    number of binary blobs          (0)
 *   uint32    per-particle userflags present  (1: generation number)
 *   uint32    polarisation present            (0)
 *   uint32    single precision                (0: all floating fields are double)
 *   int32     universal PDG code              (0: PDG code stored per particle)
 *   uint32    particle record size [bytes]    (OSH_MCPL_RECORD_SIZE)
 *   uint32    universal weight present        (0: weight stored per particle)
 *   string    source program name
 *   string    comment, repeated "number of comments" times
 *   records   one OSH_MCPL_RECORD_SIZE-byte record per particle
 *
 * A string is a uint32 byte count followed by the bytes, without a terminator.
 *
 * One particle record (double precision, no polarisation):
 *
 *   double[3] position [cm]
 *   double[3] direction and kinetic energy [MeV], packed (pack_direction_ekin())
 *   double    time [ms]  (always 0: openshieldhit does not track time)
 *   double    weight
 *   int32     PDG code
 *   uint32    userflags  (generation number)
 *
 * A comment of the form "stat:sum:<key>:<24-character value>" is an MCPL
 * statistic that readers can parse and that mcpl merging sums across files.
 */

#include "scoring/save/osh_scoring_save_mcpl.h"

#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "scoring/runtime/osh_scoring_mcpl_record.h"
#include "scoring/runtime/osh_scoring_output_runtime.h"
#include "scoring/runtime/osh_scoring_runtime.h"

/* 7 doubles (position, packed direction + energy, time) + weight + PDG + userflags. */
#define OSH_MCPL_RECORD_SIZE ((7u * 8u) + 8u + 4u + 4u)

/* Width of the value field of a "stat:sum:" comment, fixed by the format so a
 * merging tool can rewrite the value in place. */
#define OSH_MCPL_STATSUM_WIDTH 24

static char const k_mcpl_srcname[] = "openshieldhit";
static char const k_mcpl_comment_userflags[] =
    "userflags: generation number (0 = beam primary, N = Nth-generation secondary)";
/* MCPL standardises no key name for the primary count, so every producer picks
 * its own (Geant4 phase-space writers commonly use "launched_primaries").  A
 * consumer reading the wrong key silently mis-scales every downstream result
 * rather than failing, so the file names the key in a comment as well. */
static char const k_mcpl_comment_nstat[] =
    "nstat (stat:sum): number of beam primaries this run represents; divide tallies derived "
    "from these particles by it to get a per-primary result";

/* ---- little-endian primitives (return 1 on success, 0 on a write error) ---- */

static int put_bytes(FILE *fp, void const *data, size_t n) {
    return fwrite(data, 1u, n, fp) == n;
}

static int put_u32(FILE *fp, uint32_t v) {
    unsigned char b[4];
    int i;

    for (i = 0; i < 4; ++i) {
        b[i] = (unsigned char) ((v >> (8 * i)) & 0xffu);
    }
    return put_bytes(fp, b, sizeof(b));
}

static int put_u64(FILE *fp, uint64_t v) {
    unsigned char b[8];
    int i;

    for (i = 0; i < 8; ++i) {
        b[i] = (unsigned char) ((v >> (8 * i)) & 0xffu);
    }
    return put_bytes(fp, b, sizeof(b));
}

/* IEEE-754 binary64, the representation MCPL stores. */
static int put_f64(FILE *fp, double v) {
    uint64_t bits;

    memcpy(&bits, &v, sizeof(bits));
    return put_u64(fp, bits);
}

static int put_string(FILE *fp, char const *s) {
    size_t n = strlen(s);

    return put_u32(fp, (uint32_t) n) && put_bytes(fp, s, n);
}

/* ---- record packing ------------------------------------------------------ */

/* A unit direction is expected; a record booked from st->w is one up to
 * floating-point drift, which this removes.  A degenerate (near-zero) vector
 * maps to +Z rather than dividing by ~0. */
static void normalize_direction(double dir[3]) {
    double const norm2 = (dir[0] * dir[0]) + (dir[1] * dir[1]) + (dir[2] * dir[2]);
    double inv_norm;

    if (!(norm2 > 1.0e-20)) {
        dir[0] = 0.0;
        dir[1] = 0.0;
        dir[2] = 1.0;
        return;
    }
    inv_norm = 1.0 / sqrt(norm2);
    dir[0] *= inv_norm;
    dir[1] *= inv_norm;
    dir[2] *= inv_norm;
}

/* Pack a unit direction and a kinetic energy into three values with MCPL's
 * Adaptive Projection Packing (format version 3, Kittelmann 2017).
 *
 * Two direction components are stored and the third is recovered from
 * |u| = 1.  To keep that recovery precise, the component recovered is always
 * the largest one in magnitude (never below 1/sqrt(3)).  The reader tells which
 * one it was because the stored fields are all of magnitude <= 1, except 1/z,
 * which takes the place of x or y when z is not the largest:
 *
 *   |z| largest:  (x,   y,   E * sign(z))
 *   |x| largest:  (1/z, y,   E * sign(x))
 *   |y| largest:  (x,   1/z, E * sign(y))
 *
 * The kinetic energy E >= 0 travels in the third field, whose sign bit carries
 * the sign of the recovered component (also for E = 0, via copysign). */
static void pack_direction_ekin(double const dir[3], double ekin, double out[3]) {
    double const ax = fabs(dir[0]);
    double const ay = fabs(dir[1]);
    double inv_z;
    double sign_source;

    if (fabs(dir[2]) < fmax(ax, ay)) {
        /* |z| < max(|x|,|y|) <= 1, so 1/z has magnitude > 1.  z == 0 is stored as
         * +infinity, which a reader maps back to z = 0. */
        inv_z = HUGE_VAL;
        if (dir[2] != 0.0) {
            inv_z = 1.0 / dir[2];
        }
        if (ax >= ay) {
            out[0] = inv_z;
            out[1] = dir[1];
            sign_source = dir[0];
        } else {
            out[0] = dir[0];
            out[1] = inv_z;
            sign_source = dir[1];
        }
    } else {
        out[0] = dir[0];
        out[1] = dir[1];
        sign_source = dir[2];
    }
    out[2] = copysign(ekin, sign_source);
}

static int write_record(FILE *fp, struct osh_scoring_mcpl_record const *rec) {
    double dir[3];
    double packed[3];
    double ekin;

    dir[0] = rec->direction[0];
    dir[1] = rec->direction[1];
    dir[2] = rec->direction[2];
    normalize_direction(dir);
    /* A booked record cannot legitimately carry a negative energy (st->q[3] is
     * an exit energy); clamp so the sign bit stays free for the packing. */
    ekin = 0.0;
    if (rec->ekin > 0.0) {
        ekin = rec->ekin;
    }
    pack_direction_ekin(dir, ekin, packed);

    return put_f64(fp, rec->position[0]) && put_f64(fp, rec->position[1]) && put_f64(fp, rec->position[2])
           && put_f64(fp, packed[0]) && put_f64(fp, packed[1]) && put_f64(fp, packed[2]) && put_f64(fp, 0.0)
           && put_f64(fp, rec->weight) && put_u32(fp, (uint32_t) rec->pdgcode) && put_u32(fp, rec->gen);
}

/* ---- header -------------------------------------------------------------- */

/* Format "stat:sum:<key>:<value>" with the value right-aligned in exactly
 * OSH_MCPL_STATSUM_WIDTH characters: %.15g when that round-trips, else %.17g
 * (lossless).  value must be finite and >= 0.  Returns 1 on success. */
static int format_statsum(char *buf, size_t cap, char const *key, double value) {
    char val[OSH_MCPL_STATSUM_WIDTH + 8];
    int n;

    n = snprintf(val, sizeof(val), "%*.15g", OSH_MCPL_STATSUM_WIDTH, value);
    if (n != OSH_MCPL_STATSUM_WIDTH || strtod(val, NULL) != value) {
        n = snprintf(val, sizeof(val), "%*.17g", OSH_MCPL_STATSUM_WIDTH, value);
    }
    if (n != OSH_MCPL_STATSUM_WIDTH) {
        return 0;
    }
    n = snprintf(buf, cap, "stat:sum:%s:%s", key, val);
    return n > 0 && (size_t) n < cap;
}

static int write_header(FILE *fp, uint64_t nparticles, unsigned long long nstat) {
    static unsigned char const magic[8] = {'M', 'C', 'P', 'L', '0', '0', '3', 'L'};
    char statsum[96];

    if (!format_statsum(statsum, sizeof(statsum), "nstat", (double) nstat)) {
        return 0;
    }
    return put_bytes(fp, magic, sizeof(magic)) && put_u64(fp, nparticles) && put_u32(fp, 3u) /* comments */
           && put_u32(fp, 0u)                                                                /* blobs */
           && put_u32(fp, 1u)                                                                /* userflags */
           && put_u32(fp, 0u)                                                                /* polarisation */
           && put_u32(fp, 0u)                                                                /* single precision */
           && put_u32(fp, 0u)                                                                /* universal PDG */
           && put_u32(fp, OSH_MCPL_RECORD_SIZE) && put_u32(fp, 0u)                           /* universal weight */
           && put_string(fp, k_mcpl_srcname) && put_string(fp, k_mcpl_comment_userflags)
           && put_string(fp, k_mcpl_comment_nstat) && put_string(fp, statsum);
}

/* Output path: the filename with ".mcpl" appended unless it already ends in it.
 * Caller frees; NULL on allocation failure. */
static char *mcpl_path(char const *filename) {
    static char const ext[] = ".mcpl";
    size_t const n = strlen(filename);
    size_t const ne = sizeof(ext) - 1u;
    char *path;

    path = (char *) malloc(n + ne + 1u);
    if (!path) {
        return NULL;
    }
    memcpy(path, filename, n + 1u);
    if (n < ne || strcmp(filename + n - ne, ext) != 0) {
        memcpy(path + n, ext, ne + 1u);
    }
    return path;
}

enum osh_status osh_scoring_save_mcpl_output(struct osh_scoring_workspace const *ws,
                                             struct osh_scoring_runtime const *rt,
                                             unsigned long long nstat,
                                             size_t output_idx) {
    struct osh_scoring_output_runtime const *out;
    struct osh_scoring_page_runtime const *page;
    struct osh_scoring_accumulator const *acc;
    char *path;
    FILE *fp;
    size_t count;
    size_t i;
    int ok;

    (void) ws;

    if (!rt || output_idx >= rt->noutputs) {
        return OSH_EINVAL;
    }
    if (nstat == 0ull) {
        return OSH_EINVAL;
    }

    out = &rt->outputs[output_idx];
    /* osh_scoring_compile() already enforces this shape for FileFormat MCPL
     * (Phase 2 validation); re-check rather than trust the caller blindly. */
    if (out->npages != 1u) {
        return OSH_ENOTSUP;
    }
    if (!out->filename || out->filename[0] == '\0') {
        return OSH_EINVAL;
    }
    page = &rt->pages[out->page_indices[0]];
    acc = &page->acc;
    if (page->score_kind != OSH_SCORING_SCORE_MCPL || !acc->mcpl_records || !acc->mcpl_count) {
        return OSH_ESTATE;
    }
    count = *acc->mcpl_count;
    if (count > acc->mcpl_capacity) {
        return OSH_ESTATE; /* would indicate a hot-path bound-check bug, not user error */
    }

    path = mcpl_path(out->filename);
    if (!path) {
        return OSH_ENOMEM;
    }
    fp = fopen(path, "wb");
    if (!fp) {
        free(path);
        return OSH_EIO;
    }

    ok = write_header(fp, (uint64_t) count, nstat);
    for (i = 0; ok && i < count; ++i) {
        ok = write_record(fp, &acc->mcpl_records[i]);
    }
    if (fclose(fp) != 0) {
        ok = 0;
    }
    if (!ok) {
        /* A short file would still carry the full record count in its header;
         * remove it rather than leave a file that looks complete. */
        (void) remove(path);
        free(path);
        return OSH_EIO;
    }
    free(path);
    return OSH_OK;
}
