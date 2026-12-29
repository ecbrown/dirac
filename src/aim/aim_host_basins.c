/*
 * aim_host_basins.c -- host adapter over aim_integrate_basins_sym_tol.
 *
 * Delegates whole-molecule adaptive basin integration to
 * aim_integrate_basins_sym_tol (tol_N = 5e-5 e, tol_E = 3e-4 Ha, max 400000
 * rays) with certified symmetry orbit reduction and unfolding, unpacking each
 * atom's aim_basin_report into report_out9 and preserving host-supplied Z/xyz
 * overrides and AIM_XC_UNAVAILABLE NaN masking.
 *
 * Returns AIM_OK with every output written (including when basins did not
 * converge; *n_unconverged_atoms_out counts them), or AIM_ERR_UNSUPPORTED when
 * compute_iqa is asked of a wavefunction without a pair density.
 *
 * Every nucleus needs a density maximum of its own within 0.3 bohr (CONVENTIONS.md, K3). A nucleus is a centre
 * with atomic_number > 0 and a positive charge; ghost and point-charge centres are none. The maxima are the
 * (3,-3) points of the caller's critical-point search, and nuclei and maxima are matched one to one, nearest pair
 * first. A nucleus left without one would get an empty basin of charge +Z, and the basin that holds it would lack
 * that charge, so the call returns AIM_HOST_REFUSED before any integration. nucleus_gap_out then holds, for each
 * such nucleus, the distance to the nearest listed maximum (-2 when none is listed) and that maximum's position;
 * it holds -1 for every other centre. A failed search (n_cps < 0) is returned as it is.
 *
 * SPDX-License-Identifier: MIT
 */
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#include <aim.h>

#define HOST_TOL_N    5e-5 /* electrons per atom */
#define HOST_TOL_E    3e-4 /* hartree per atom */
#define HOST_MAX_RAYS 400000
#define HOST_NUCLEUS_RADIUS 0.3   /* bohr */
#define AIM_HOST_REFUSED (-101)   /* outside the library's status codes */

static double host_distance(const double *a, const double *b)
{
    return sqrt((a[0] - b[0]) * (a[0] - b[0]) + (a[1] - b[1]) * (a[1] - b[1]) + (a[2] - b[2]) * (a[2] - b[2]));
}

/* The number of nuclei without a maximum of their own, or AIM_ERR_NOMEM. */
static int32_t host_nuclei_without_maximum(
    int32_t nat, const int32_t *atomic_number, const double *atomic_Z, const double *atom_xyz,
    int32_t n_cps, const aim_cp *cps, double *gap_out)
{
    int32_t *owns = (int32_t *)calloc((size_t)nat, sizeof(*owns));
    int32_t *taken = (int32_t *)calloc((size_t)n_cps + 1u, sizeof(*taken));
    if (!owns || !taken) {
        free(owns);
        free(taken);
        return AIM_ERR_NOMEM;
    }
    for (;;) {
        double best = HOST_NUCLEUS_RADIUS;
        int32_t best_a = -1, best_i = -1;
        for (int32_t a = 0; a < nat; ++a) {
            if (owns[a] || atomic_number[a] <= 0 || !(atomic_Z[a] > 0.0)) continue;
            for (int32_t i = 0; i < n_cps; ++i) {
                if (taken[i] || cps[i].type != AIM_CP_ATTRACTOR) continue;
                double d = host_distance(cps[i].xyz, &atom_xyz[3 * a]);
                if (d <= best) { best = d; best_a = a; best_i = i; }
            }
        }
        if (best_a < 0) break;
        owns[best_a] = 1;
        taken[best_i] = 1;
    }
    int32_t missing = 0;
    for (int32_t a = 0; a < nat; ++a) {
        double *gap = &gap_out[4 * a];
        gap[0] = -1.0;
        gap[1] = gap[2] = gap[3] = 0.0;
        if (owns[a] || atomic_number[a] <= 0 || !(atomic_Z[a] > 0.0)) continue;
        ++missing;
        gap[0] = -2.0;
        for (int32_t i = 0; i < n_cps; ++i) {
            if (cps[i].type != AIM_CP_ATTRACTOR) continue;
            double d = host_distance(cps[i].xyz, &atom_xyz[3 * a]);
            if (gap[0] < 0.0 || d < gap[0]) {
                gap[0] = d;
                memcpy(&gap[1], cps[i].xyz, 3u * sizeof(double));
            }
        }
    }
    free(owns);
    free(taken);
    return missing;
}

AIM_API int32_t aim_host_integrate_basins(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    const double *atomic_Z,         /* [natom] */
    const double *atom_xyz,         /* [3 * natom] */
    int32_t compute_iqa,
    int32_t sym_mode,               /* AIM_SYM_MAXIMAL or AIM_SYM_C1 */
    int32_t unfold_full_orbit,
    aim_atom_result *atoms_out,
    int32_t *n_unique_computed_out, /* may be NULL */
    double *delta_pair_out,         /* may be NULL */
    double *summary_out4,           /* may be NULL */
    double *report_out9,            /* [9 * natom], aim_basin_report members in order */
    int32_t *n_unconverged_atoms_out,
    const int32_t *atomic_number,   /* [natom], 0 for a ghost or point-charge centre */
    int32_t n_cps,                  /* what aim_find_critical_points returned */
    const aim_cp *cps,              /* [n_cps], its list */
    double *nucleus_gap_out);       /* [4 * natom] */

int32_t aim_host_integrate_basins(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    const double *atomic_Z,
    const double *atom_xyz,
    int32_t compute_iqa,
    int32_t sym_mode,
    int32_t unfold_full_orbit,
    aim_atom_result *atoms_out,
    int32_t *n_unique_computed_out,
    double *delta_pair_out,
    double *summary_out4,
    double *report_out9,
    int32_t *n_unconverged_atoms_out,
    const int32_t *atomic_number,
    int32_t n_cps,
    const aim_cp *cps,
    double *nucleus_gap_out)
{
    if (!wfn || !atoms_out || !report_out9 || !n_unconverged_atoms_out || !atomic_Z || !atom_xyz ||
        !atomic_number || (n_cps > 0 && !cps) || !nucleus_gap_out) {
        return AIM_ERR_ARG;
    }
    *n_unconverged_atoms_out = 0;
    if (n_unique_computed_out) *n_unique_computed_out = 0;
    int32_t nat = aim_wfn_natoms(wfn);
    if (nat <= 0) return AIM_ERR_ARG;
    memset(atoms_out, 0, (size_t)nat * sizeof(aim_atom_result));
    memset(report_out9, 0, 9u * (size_t)nat * sizeof(double));
    if (n_cps < 0) return n_cps;
    int32_t missing = host_nuclei_without_maximum(nat, atomic_number, atomic_Z, atom_xyz, n_cps, cps, nucleus_gap_out);
    if (missing != 0) return missing < 0 ? missing : AIM_HOST_REFUSED;
    int32_t no_pair_density = 0;
    if (compute_iqa) {
        int32_t tier = 0;
        int32_t rc_xc = aim_wfn_xc_info(wfn, &tier, NULL, NULL);
        if (rc_xc != AIM_OK) return rc_xc;
        if (tier == AIM_XC_UNAVAILABLE) {
            no_pair_density = 1;
            compute_iqa = 0;
        }
    }
    aim_basin_report *reps = (aim_basin_report *)calloc((size_t)nat, sizeof(*reps));
    if (!reps) return AIM_ERR_NOMEM;

    int32_t rc = aim_integrate_basins_sym_tol(
        ctx, wfn, HOST_TOL_N, HOST_TOL_E, HOST_MAX_RAYS,
        compute_iqa, sym_mode, unfold_full_orbit,
        atoms_out, reps, n_unique_computed_out, delta_pair_out, summary_out4);
    if (rc != AIM_OK && rc != AIM_ERR_CONVERGE) {
        free(reps);
        return rc;
    }

    for (int32_t a = 0; a < nat; ++a) {
        double *rep = &report_out9[9 * a];
        rep[0] = reps[a].radial_error_N;
        rep[1] = reps[a].radial_error_L;
        rep[2] = reps[a].radial_error_E;
        rep[3] = reps[a].angular_error_N;
        rep[4] = reps[a].angular_error_E;
        rep[5] = (double)reps[a].n_rays;
        rep[6] = (double)reps[a].n_points;
        rep[7] = (double)reps[a].n_unconverged_panels;
        rep[8] = (double)reps[a].converged;

        if (atomic_Z) {
            /* A basin carries the charge of every nucleus inside it. The row of a nucleus held by the basin of another
             * row (host_basin > 0) is not a basin and carries none. */
            double z = atoms_out[a].host_basin > 0 ? 0.0 : atomic_Z[a];
            for (int32_t b = 0; b < nat; ++b) if (atoms_out[b].host_basin == a + 1) z += atomic_Z[b];
            atoms_out[a].nuclear_charge = z;
            atoms_out[a].q = z - atoms_out[a].N;
        }
        if (atom_xyz) memcpy(atoms_out[a].center, &atom_xyz[3 * a], 3u * sizeof(double));
        if (no_pair_density) { /* not computed: never E_BIE = G */
            atoms_out[a].V_BIE = atoms_out[a].E_BIE = NAN;
            rep[2] = rep[4] = NAN;
        }
        if (!reps[a].converged) ++*n_unconverged_atoms_out;
    }
    if (summary_out4 && no_pair_density) summary_out4[2] = NAN;
    free(reps);
    return no_pair_density ? AIM_ERR_UNSUPPORTED : AIM_OK;
}
