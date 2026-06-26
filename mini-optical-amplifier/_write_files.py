#!/usr/bin/env python3
"""Generate remaining source files for mini-optical-amplifier."""
import os

BASE = r"F:\nano-everything\mini-electronic-info\12. mini-optical-fiber-comm\mini-optical-amplifier"
SRC = os.path.join(BASE, "src")

def w(fname, content):
    path = os.path.join(SRC, fname)
    with open(path, "w") as f:
        f.write(content)
    print(f"Wrote {fname}: {len(content.splitlines())} lines")

# ---- edfa.c ----
edfa_c = """/**
 * @file edfa.c
 * @brief EDFA simulation using the Giles model with Runge-Kutta solver
 *
 * This file implements the complete Giles model for Erbium-Doped Fiber
 * Amplifiers, including two-level rate equations with cooperative
 * upconversion, propagation equations for pump/signal/ASE, Runge-Kutta
 * 4th order numerical integration, and shooting method for two-point
 * boundary value problems.
 *
 * References:
 *   - Giles & Desurvire, J. Lightwave Technol., vol. 9, no. 2, 1991
 *   - Desurvire, "EDFA Principles and Applications", Wiley, 1994
 *
 * Knowledge coverage:
 *   L2 - EDFA architecture, pumping schemes, three configurations
 *   L3 - Giles model coupled ODEs (nonlinear, first-order)
 *   L5 - RK4 solver, shooting method for BVP, steady-state inversion
 *   L6 - EDFA gain, saturation, ASE, noise figure analysis
 *   L7 - Gain spectrum computation, multi-wavelength modeling
 *   L8 - Transient gain dynamics, cooperative upconversion effects
 */

#include "edfa.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/*===========================================================================
 * L2: EDFA Parameter Presets
 *
 * Three standard configurations:
 *   1. Booster: High output power (+17 to +23 dBm), moderate gain (10-20 dB)
 *   2. Pre-amplifier: High gain (25-40 dB), low noise (NF < 5 dB)
 *   3. In-line: Moderate gain (15-25 dB), optimized for cascading
 *===========================================================================*/

void edfa_params_init_booster(EDFAParams* ep)
{
    if (!ep) return;
    memset(ep, 0, sizeof(EDFAParams));
    oa_material_edfa_al_silica(&ep->material);
    ep->fiber_length              = 8.0;
    ep->er_concentration_ppm      = 800.0;
    ep->er_concentration_m3       = ep->material.n_ion_density;
    ep->num_aperture              = 0.24;
    ep->core_diameter_um          = 4.5;
    ep->cutoff_wavelength         = 920e-9;
    ep->splice_loss_input_db      = 0.2;
    ep->splice_loss_output_db     = 0.2;
    ep->isolator_loss_db          = 0.5;
    ep->wdm_coupler_loss_db       = 0.3;
    ep->gain_flattening_filter_loss_db = 0.0;
    ep->pump_type                 = EDFA_PUMP_980NM;
    ep->num_stages                = EDFA_STAGE_SINGLE;
    ep->has_gain_flattening_filter = 0;
    ep->has_mid_stage_access      = 0;
}

void edfa_params_init_preamp(EDFAParams* ep)
{
    if (!ep) return;
    memset(ep, 0, sizeof(EDFAParams));
    oa_material_edfa_standard(&ep->material);
    ep->fiber_length              = 25.0;
    ep->er_concentration_ppm      = 200.0;
    ep->er_concentration_m3       = ep->material.n_ion_density;
    ep->num_aperture              = 0.22;
    ep->core_diameter_um          = 3.5;
    ep->cutoff_wavelength         = 920e-9;
    ep->splice_loss_input_db      = 0.15;
    ep->splice_loss_output_db     = 0.15;
    ep->isolator_loss_db          = 0.5;
    ep->wdm_coupler_loss_db       = 0.3;
    ep->gain_flattening_filter_loss_db = 0.0;
    ep->pump_type                 = EDFA_PUMP_980NM;
    ep->num_stages                = EDFA_STAGE_SINGLE;
    ep->has_gain_flattening_filter = 0;
    ep->has_mid_stage_access      = 0;
}

void edfa_params_init_inline(EDFAParams* ep)
{
    if (!ep) return;
    memset(ep, 0, sizeof(EDFAParams));
    oa_material_edfa_standard(&ep->material);
    ep->fiber_length              = 15.0;
    ep->er_concentration_ppm      = 350.0;
    ep->er_concentration_m3       = ep->material.n_ion_density;
    ep->num_aperture              = 0.22;
    ep->core_diameter_um          = 4.0;
    ep->cutoff_wavelength         = 920e-9;
    ep->splice_loss_input_db      = 0.2;
    ep->splice_loss_output_db     = 0.2;
    ep->isolator_loss_db          = 0.5;
    ep->wdm_coupler_loss_db       = 0.3;
    ep->gain_flattening_filter_loss_db = 1.5;
    ep->pump_type                 = EDFA_PUMP_980NM;
    ep->num_stages                = EDFA_STAGE_DUAL;
    ep->has_gain_flattening_filter = 1;
    ep->has_mid_stage_access      = 1;
}

/*===========================================================================
 * L3: Giles Model State Initialization
 *
 * Allocates memory for all spatial arrays and sets up the wavelength
 * grid. The ASE spectral bins cover the C+L band (1520-1620 nm) to
 * capture broadband gain and noise characteristics.
 *===========================================================================*/

int edfa_giles_init(EDFAGilesState* gs, const EDFAParams* ep,
    int nz, int nch, int n_ase)
{
    int k;
    double lambda_start, lambda_end, lambda_step;

    if (!gs || !ep || nz < 2 || nch < 1 || n_ase < 2) return -1;
    memset(gs, 0, sizeof(EDFAGilesState));

    gs->nz = nz;
    gs->dz = ep->fiber_length / (double)(nz - 1);
    gs->nch = nch;
    gs->n_ase = n_ase;

    /* Allocate spatial arrays */
    gs->z  = (double*)malloc((size_t)nz * sizeof(double));
    gs->Pp_fwd = (double*)malloc((size_t)nz * sizeof(double));
    gs->Pp_bwd = (double*)malloc((size_t)nz * sizeof(double));
    gs->N1 = (double*)malloc((size_t)nz * sizeof(double));
    gs->N2 = (double*)malloc((size_t)nz * sizeof(double));

    if (!gs->z || !gs->Pp_fwd || !gs->Pp_bwd || !gs->N1 || !gs->N2) {
        edfa_giles_free(gs);
        return -1;
    }

    /* Initialize spatial grid z[i] = i * dz */
    for (k = 0; k < nz; k++) {
        gs->z[k] = k * gs->dz;
        gs->Pp_fwd[k] = 0.0;
        gs->Pp_bwd[k] = 0.0;
        gs->N1[k] = 0.0;
        gs->N2[k] = 0.0;
    }

    /* Physical parameters from EDFA material */
    gs->N_total  = ep->material.n_ion_density;
    gs->Gamma_s  = ep->material.signal_overlap;
    gs->Gamma_p  = ep->material.pump_overlap;
    gs->alpha_bg = ep->material.background_loss;
    gs->tau      = ep->material.tau_radiative;
    gs->A_eff    = M_PI * ep->material.core_radius * ep->material.core_radius;

    /* Default pump cross-sections for 980 nm */
    gs->sig_abs_p = ep->material.sigma_abs_980;
    gs->sig_ems_p = 0.0;

    /* ASE wavelength grid: uniform spacing over 100 nm */
    lambda_start = 1520e-9;
    lambda_end   = 1620e-9;
    lambda_step  = (lambda_end - lambda_start) / (double)(n_ase - 1);
    for (k = 0; k < n_ase && k < EDFA_MAX_ASE_SLOTS; k++) {
        gs->ase_lambda[k] = lambda_start + k * lambda_step;
    }

    return 0;
}

void edfa_giles_free(EDFAGilesState* gs)
{
    if (!gs) return;
    free(gs->z);         gs->z = NULL;
    free(gs->Pp_fwd);    gs->Pp_fwd = NULL;
    free(gs->Pp_bwd);    gs->Pp_bwd = NULL;
    free(gs->N1);        gs->N1 = NULL;
    free(gs->N2);        gs->N2 = NULL;
    gs->nz = 0;
    gs->nch = 0;
    gs->n_ase = 0;
}
"""

w("edfa_part1.c", edfa_c)  # We'll concatenate parts later
