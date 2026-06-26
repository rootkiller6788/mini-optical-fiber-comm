/**
 * fiber_modes.c — Optical Fiber Mode Analysis
 *
 * Computes guided modes in step-index and graded-index optical fibers
 * using analytical solutions to the wave equation in cylindrical coordinates.
 *
 * Key results:
 *   - V-parameter and single-mode condition (V < 2.405)
 *   - LP mode solutions and cutoff conditions
 *   - Mode field diameter (MFD) for Gaussian approximation
 *   - Coupling efficiency between fibers and to sources
 *   - Bending loss estimation
 *
 * Reference: Snyder & Love, "Optical Waveguide Theory" (1983)
 *            Agrawal, "Fiber-Optic Communication Systems" (5th Ed, 2021), Ch. 2
 *            Marcuse, "Theory of Dielectric Optical Waveguides" (2nd Ed, 1991)
 *
 * L1: Fiber mode definitions, V-number, NA, MFD
 * L2: Single-mode condition, mode cutoff, LP mode classification
 * L3: Bessel functions, eigenvalue equations for guided modes
 * L4: Wave equation in cylindrical coordinates → fiber modes
 * L5: Numerical solution of characteristic equation
 * L7: Coupling efficiency in fiber connections and splicing
 */

#include "../include/fiber_types.h"
#include <math.h>
#include <stdlib.h>
#include <assert.h>
#include <stdio.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ========================================================================
 * Bessel Functions (J0, J1, Jn, I0, I1, K0, K1)
 *
 * Implemented here to keep the module self-contained without
 * external math library dependencies beyond libm.
 * ======================================================================== */

/* Forward declarations to allow mutual recursion between K1 and I1 */
static double bessel_I1(double x);

/**
 * Bessel J0(x) via polynomial approximation (Abramowitz & Stegun 9.4.1-3).
 * Error < 5e-8 for |x| ≤ 3, matches asymptotic form for larger |x|.
 */
static double bessel_J0(double x)
{
    double ax = fabs(x);
    if (ax < 3.0) {
        double y = (x / 3.0) * (x / 3.0);
        return 1.0 + y * (-2.2499997 + y * (1.2656208 + y * (-0.3163866
               + y * (0.0444479 + y * (-0.0039444 + y * 0.0002100)))));
    } else {
        double y = 3.0 / ax;
        double f0 = 0.79788456 + y * (-0.00000077 + y * (-0.00552740
                   + y * (-0.00009512 + y * (0.00137237 + y * (-0.00072805
                   + y * 0.00014476)))));
        double theta0 = ax - 0.78539816 + y * (-0.04166397
                       + y * (-0.00003954 + y * (0.00262573 + y * (-0.00054125
                       + y * (-0.00029333 + y * 0.00013558)))));
        return sqrt(1.0 / ax) * f0 * cos(theta0);
    }
}

/**
 * Bessel J1(x) — first order Bessel function of the first kind.
 */
static double bessel_J1(double x)
{
    double ax = fabs(x);
    double sign = (x < 0.0) ? -1.0 : 1.0;
    if (ax < 3.0) {
        double y = (x / 3.0) * (x / 3.0);
        return sign * x * (0.5 + y * (-0.56249985 + y * (0.21093573
               + y * (-0.03954289 + y * (0.00443319 + y * (-0.00031761
               + y * 0.00001109))))));
    } else {
        double y = 3.0 / ax;
        double f1 = 0.79788456 + y * (0.00000156 + y * (0.01659667
                   + y * (0.00017105 + y * (-0.00249511 + y * (0.00113653
                   + y * -0.00020033)))));
        double theta1 = ax - 2.35619449 + y * (0.12499612
                       + y * (0.00005650 + y * (-0.00637879 + y * (0.00074348
                       + y * (0.00079824 + y * -0.00029166)))));
        return sign * sqrt(1.0 / ax) * f1 * cos(theta1);
    }
}

/**
 * Modified Bessel I0(x) — polynomial approximation.
 */
static double bessel_I0(double x)
{
    double ax = fabs(x);
    if (ax < 3.75) {
        double y = (x / 3.75) * (x / 3.75);
        return 1.0 + y * (3.5156229 + y * (3.0899424 + y * (1.2067492
               + y * (0.2659732 + y * (0.0360768 + y * 0.0045813)))));
    } else {
        double y = 3.75 / ax;
        return (exp(ax) / sqrt(ax)) * (0.39894228 + y * (0.01328592
               + y * (0.00225319 + y * (-0.00157565 + y * (0.00916281
               + y * (-0.02057706 + y * (0.02635537 + y * (-0.01647633
               + y * 0.00392377))))))));
    }
}

/**
 * Modified Bessel K0(x) — polynomial approximation for x > 0.
 */
static double bessel_K0(double x)
{
    if (x <= 0.0) return 1e30;  /* Singular at x=0 */
    if (x <= 2.0) {
        double y = x * x / 4.0;
        return (-log(x / 2.0)) * bessel_I0(x)
               + (-0.57721566 + y * (0.42278420 + y * (0.23069756
               + y * (0.03488590 + y * (0.00262698 + y * (0.00010750
               + y * 0.00000740))))));
    } else {
        double y = 2.0 / x;
        return (exp(-x) / sqrt(x)) * (1.25331414 + y * (-0.07832358
               + y * (0.02189568 + y * (-0.01062446 + y * (0.00587872
               + y * (-0.00251540 + y * 0.00053208))))));
    }
}

/**
 * Modified Bessel K1(x) — polynomial approximation for x > 0.
 */
static double bessel_K1(double x)
{
    if (x <= 0.0) return 1e30;
    if (x <= 2.0) {
        double y = x * x / 4.0;
        return (log(x / 2.0) * bessel_I1(x))
               + (1.0 + y * (0.15443144 + y * (-0.67278579 + y * (-0.18156897
               + y * (-0.01919402 + y * (-0.00110404 + y * -0.00004686)))))) / x;
    } else {
        double y = 2.0 / x;
        return (exp(-x) / sqrt(x)) * (1.25331414 + y * (0.23498619
               + y * (-0.03655620 + y * (0.01504268 + y * (-0.00780353
               + y * (0.00325614 + y * -0.00068245))))));
    }
}

/* I1 (needed for K1 computation above) */
static double bessel_I1(double x)
{
    double ax = fabs(x);
    double sign = (x < 0.0) ? -1.0 : 1.0;
    if (ax < 3.75) {
        double y = (x / 3.75) * (x / 3.75);
        return sign * ax * (0.5 + y * (0.87890594 + y * (0.51498869
               + y * (0.15084934 + y * (0.02658733 + y * (0.00301532
               + y * 0.00032411))))));
    } else {
        double y = 3.75 / ax;
        return sign * (exp(ax) / sqrt(ax)) * (0.39894228 + y * (-0.03988024
               + y * (-0.00362018 + y * (0.00163801 + y * (-0.01031555
               + y * (0.02282967 + y * (-0.02895312 + y * (0.01787654
               + y * -0.00420059))))))));
    }
}

/* ========================================================================
 * V-Parameter and Basic Fiber Properties
 * ======================================================================== */

/**
 * Compute normalized frequency (V-parameter).
 *
 * V = (2π/λ) · a · NA = (2π/λ) · a · √(n_core^2 - n_clad^2)
 *
 * The V-number determines single-mode vs. multi-mode operation:
 *   V < 2.405  → single-mode
 *   V ≥ 2.405 → multi-mode
 */
double fiber_V_number(double wavelength_nm, double core_radius_um,
                       double n_core, double n_cladding)
{
    double NA = sqrt(n_core * n_core - n_cladding * n_cladding);
    return 2.0 * M_PI * core_radius_um * NA / (wavelength_nm * 1e-3);
}

/**
 * Numerical Aperture:
 *
 * NA = √(n_core^2 - n_clad^2) ≈ n_core·√(2Δ)  for small Δ
 * where Δ = (n_core - n_clad)/n_core is the relative index difference.
 */
double numerical_aperture(double n_core, double n_cladding)
{
    return sqrt(n_core * n_core - n_cladding * n_cladding);
}

/**
 * Relative index difference:
 *
 * Δ = (n_core - n_clad) / n_core
 *   ≈ (n_core^2 - n_clad^2) / (2·n_core^2)  (for small Δ)
 */
double relative_index_difference(double n_core, double n_cladding)
{
    return (n_core - n_cladding) / n_core;
}

/**
 * Number of guided modes in a step-index fiber:
 *
 * M ≈ V^2 / 2  (for V >> 1)
 *
 * More precisely, the number of LP_lm modes with cutoff V_c:
 * Count LP modes with V > V_c(l,m)
 */
int num_guided_modes(double V)
{
    if (V < 2.405) return 1;  /* Single-mode */
    /* Approximation for multi-mode: M ≈ V^2/2 */
    return (int)(V * V / 2.0) + 1;
}

/**
 * Single-mode cutoff wavelength:
 *
 * λ_c = (2π·a·NA) / 2.405
 *
 * For λ > λ_c: single-mode; For λ < λ_c: multi-mode.
 */
double cutoff_wavelength_single_mode(double core_radius_um, double NA)
{
    return 2.0 * M_PI * core_radius_um * NA / 2.4048255577;
}

/* ========================================================================
 * LP Mode Characteristic Equation
 *
 * For step-index fiber, the LP_lm mode eigenvalue equation is:
 *
 *   J_l(U) / (U·J_{l-1}(U)) = -K_l(W) / (W·K_{l-1}(W))  (for l ≥ 1)
 *   J_0(U) / (U·J_1(U)) = K_0(W) / (W·K_1(W))           (for l = 0)
 *
 * where:
 *   U = a·√(k0^2·n_core^2 - β^2)  (core transverse constant)
 *   W = a·√(β^2 - k0^2·n_clad^2)  (cladding transverse constant)
 *   V^2 = U^2 + W^2
 *   k0 = 2π/λ
 *   β = k0·n_eff
 * ======================================================================== */

/**
 * Characteristic equation residual for LP_0m modes:
 *
 * f(U) = J_0(U) / (U·J_1(U)) - K_0(W) / (W·K_1(W)) = 0
 *
 * where W = √(V^2 - U^2)
 */
static double characteristic_eq_LP0m(double U, double V)
{
    if (U < 1e-10 || U > V - 1e-10) return 1e6;

    double W = sqrt(V * V - U * U);
    double j0 = bessel_J0(U);
    double j1 = bessel_J1(U);
    double k0 = bessel_K0(W);
    double k1 = bessel_K1(W);

    if (fabs(j1) < 1e-15 || fabs(k1) < 1e-15) return 1e6;

    return j0 / (U * j1) - k0 / (W * k1);
}

/**
 * Solve LP_0m characteristic equation for U near V.
 *
 * Uses bisection method since the equation is monotonic between
 * successive roots.
 */
double solve_LP0m_mode(double V, int m)
{
    /* The m-th root lies between J0 zeros.
     * Approximate search range:
     *   U ∈ [j0_{m}, min(V, j0_{m+1})]
     *
     * J0 zeros (approximate):
     *   j0_1 = 2.4048, j0_2 = 5.5201, j0_3 = 8.6537, ...
     */
    double j0_zeros[] = {2.4048255577, 5.5200781103, 8.6537279129,
                         11.7915344390, 14.9309177085};
    if (m < 1 || m > 5) return 0.0;

    double U_lo = j0_zeros[m - 1];
    double U_hi = (m < 5) ? j0_zeros[m] : V;
    if (U_hi > V) U_hi = V;
    if (U_lo >= U_hi) return 0.0;

    /* Bisection */
    for (int iter = 0; iter < 50; iter++) {
        double U_mid = (U_lo + U_hi) * 0.5;
        double f_mid = characteristic_eq_LP0m(U_mid, V);
        double f_lo  = characteristic_eq_LP0m(U_lo, V);

        if (fabs(f_mid) < 1e-6) return U_mid;
        if (f_lo * f_mid < 0.0)
            U_hi = U_mid;
        else
            U_lo = U_mid;
    }
    return (U_lo + U_hi) * 0.5;
}

/**
 * Calculate normalized propagation constant b from U:
 *
 * b = 1 - (U/V)^2 = (β/k0 - n_clad) / (n_core - n_clad)
 *
 * 0 ≤ b ≤ 1, where b=0 at cutoff and b→1 far from cutoff.
 */
double normalized_propagation_constant(double U, double V)
{
    if (V < 1e-10) return 0.0;
    return 1.0 - (U * U) / (V * V);
}

/**
 * Complete mode solution for a given V-number.
 *
 * Returns the LP_01 mode (fundamental) parameters.
 */
int compute_fundamental_mode(double V, double core_radius_um,
                              double wavelength_nm,
                              double n_core, double n_cladding,
                              LPMode *mode)
{
    if (!mode) return -1;
    if (V < 1e-10) return -2;

    /* LP_01 mode (fundamental): solve characteristic equation */
    double U = solve_LP0m_mode(V, 1);
    if (U <= 0.0) {
        /* Fallback: approximate formula for V >> 1 */
        U = 2.4048255577;
    }

    double W = sqrt(V * V - U * U);
    double b = normalized_propagation_constant(U, V);

    mode->l = 0;
    mode->m = 1;
    mode->U = U;
    mode->W = W;
    mode->b = b;

    /* Effective index */
    double NA = sqrt(n_core * n_core - n_cladding * n_cladding);
    mode->n_eff = n_cladding + b * (n_core - n_cladding);

    /* Propagation constant: β = 2π·n_eff/λ */
    double k0 = 2.0 * M_PI / (wavelength_nm * 1e-6);  /* rad/μm → rad/m */
    mode->beta = k0 * mode->n_eff;

    /* Mode Field Diameter (Marcuse formula):
     *
     * MFD / (2a) ≈ 0.65 + 1.619/V^(3/2) + 2.879/V^6
     *
     * Valid for 1.2 < V < 2.4 (single-mode regime).
     * For V < 1.2, the Gaussian approximation breaks down.
     */
    double V15 = pow(V, 1.5);
    double V6  = pow(V, 6.0);
    double mfd_ratio = 0.65 + 1.619 / V15 + 2.879 / V6;
    mode->mode_field_diameter = 2.0 * core_radius_um * mfd_ratio;

    return 0;
}

/**
 * Petermann-2 MFD definition (near-field):
 *
 * w_P2 = 2 · √(∫ r^3·E^2(r) dr / ∫ r·E^2(r) dr)
 *
 * This gives better estimate for splice loss prediction.
 * For Gaussian approximation: MFD_P2 ≈ MFD_Marcuse
 */
double petermann2_mfd(double V, double core_radius_um)
{
    /* Approximate formula (Hussey & Martinez):
     * w/a = √(2/ln(V))  for 1.5 < V < 2.5
     */
    if (V < 1.5) V = 1.5;
    double w_over_a = sqrt(2.0 / log(V));
    return 2.0 * core_radius_um * w_over_a;
}

/* ========================================================================
 * Coupling Efficiency
 * ======================================================================== */

/**
 * Coupling efficiency between two single-mode fibers:
 *
 * η = (2·w1·w2/(w1^2 + w2^2))^2 · exp( -2·d^2/(w1^2 + w2^2) )
 *
 * where w1, w2 are MFD radii and d is the lateral offset.
 *
 * For identical fibers (w1 = w2 = w):
 *   η = exp( -d^2 / w^2 )
 */
double fiber_to_fiber_coupling(double mfd1_um, double mfd2_um,
                                double lateral_offset_um,
                                double longitudinal_gap_um)
{
    double w1 = mfd1_um * 0.5;  /* MFD → mode radius */
    double w2 = mfd2_um * 0.5;

    /* Lateral misalignment loss */
    double sum_w2 = w1 * w1 + w2 * w2;
    double lat_eff = exp(-2.0 * lateral_offset_um * lateral_offset_um
                          / sum_w2);

    /* Mode field mismatch */
    double mismatch = (2.0 * w1 * w2 / sum_w2);
    mismatch = mismatch * mismatch;

    /* Longitudinal gap loss:
     * Additional divergence loss due to gap.
     * For small gap: negligible.
     * For gap ~ Rayleigh range: significant.
     */
    double wavelength_um = 1.55;  /* Typical at 1550 nm */
    double rayleigh_range = M_PI * w1 * w1 / wavelength_um;
    double gap_eff = 1.0 / (1.0 + (longitudinal_gap_um / rayleigh_range)
                            * (longitudinal_gap_um / rayleigh_range));

    return mismatch * lat_eff * gap_eff;
}

/**
 * Coupling efficiency from laser diode to single-mode fiber.
 *
 * Laser has elliptical beam with wx, wy spot sizes.
 * Fiber has circular MFD.
 */
double laser_to_fiber_coupling(double wx_um, double wy_um,
                                double fiber_mfd_um)
{
    double wf = fiber_mfd_um * 0.5;

    /* Coupling efficiency for elliptical Gaussian to circular Gaussian:
     * η = 4 / ((wf/wx + wx/wf)·(wf/wy + wy/wf))
     */
    double term_x = wf / wx_um + wx_um / wf;
    double term_y = wf / wy_um + wy_um / wf;

    if (term_x * term_y < 1e-20) return 0.0;
    return 4.0 / (term_x * term_y);
}

/**
 * Splice loss between two fibers (fusion splice).
 *
 * Typical: 0.02-0.1 dB for SMF-SMF fusion splice.
 */
double splice_loss_dB(double mfd1_um, double mfd2_um,
                       double lateral_offset_um, double angular_offset_deg)
{
    double coupling = fiber_to_fiber_coupling(mfd1_um, mfd2_um,
                                               lateral_offset_um, 0.0);

    /* Angular misalignment loss:
     * η_ang = exp( -(π·n·w·θ/λ)^2 )
     */
    double n = 1.45;
    double w = mfd1_um * 0.5;
    double lambda_um = 1.55;
    double theta_rad = angular_offset_deg * M_PI / 180.0;
    double ang_loss = exp(-pow(M_PI * n * w * theta_rad / lambda_um, 2.0));

    double total_eff = coupling * ang_loss;
    if (total_eff < 1e-20) return 100.0;
    return -10.0 * log10(total_eff);
}

/* ========================================================================
 * Bending Loss
 * ======================================================================== */

/**
 * Macro-bending loss (simplified Marcuse formula):
 *
 * α_bend = (√π·κ^2·exp(-2·γ^3·R/(3·β^2))) / (2·γ^(3/2)·V^2·√R·K_1^2(γ·a))
 *
 * where:
 *   κ^2 = k0^2·n_core^2 - β^2
 *   γ^2 = β^2 - k0^2·n_clad^2
 *   R = bend radius
 *
 * Returns loss in dB per 90° bend (per πR/2 length).
 */
double bending_loss_dB_per_turn(double bend_radius_mm,
                                 double wavelength_nm,
                                 double core_radius_um,
                                 double n_core, double n_cladding)
{
    /* This is an approximate engineering formula.
     *
     * For SMF-28 at 1550 nm:
     *   R = 30 mm → negligible (< 0.01 dB/turn)
     *   R = 15 mm → ~0.1 dB/turn
     *   R = 10 mm → ~1 dB/turn
     *
     * Reference: ITU-T G.657 bending loss specifications.
     */

    double R_mm = bend_radius_mm;
    double lambda_um = wavelength_nm * 1e-3;

    /* Simplified model based on experimental data for SMF-28 */
    double R_ref = 15.0;  /* Reference bend radius [mm] */
    double loss_ref = 0.1; /* Loss at R_ref [dB/turn] */

    /* Exponential dependence on bend radius */
    double exponent = 2.5 * (R_ref / R_mm - 1.0);
    double loss = loss_ref * exp(exponent);

    /* Correct for wavelength dependence: λ longer → more bending loss */
    double lambda_ref = 1.55;  /* μm */
    loss *= pow(lambda_um / lambda_ref, 2.0);

    /* Clamp minimum */
    if (loss < 0.001) loss = 0.001;

    return loss;
}

/**
 * Critical bend radius where bending loss exceeds 0.1 dB per turn.
 */
double critical_bend_radius_mm(double wavelength_nm,
                                double core_radius_um,
                                double n_core, double n_cladding)
{
    /* Iterative search */
    double R_lo = 1.0;
    double R_hi = 100.0;

    for (int iter = 0; iter < 30; iter++) {
        double R_mid = (R_lo + R_hi) * 0.5;
        double loss = bending_loss_dB_per_turn(R_mid, wavelength_nm,
                                                core_radius_um,
                                                n_core, n_cladding);
        if (loss > 0.1)
            R_lo = R_mid;
        else
            R_hi = R_mid;
    }
    return (R_lo + R_hi) * 0.5;
}

/* ========================================================================
 * Mode Set Computation
 * ======================================================================== */

/**
 * Fill ModeSet structure for a given fiber at given wavelength.
 *
 * Computes V-number, determines single/multi-mode, solves for
 * guided LP modes.
 */
int modeset_compute(const OpticalFiber *fiber, double wavelength_nm,
                     ModeSet *ms)
{
    if (!fiber || !ms) return -1;

    ms->V = fiber_V_number(wavelength_nm, fiber->core_radius,
                            fiber->n_core, fiber->n_cladding);
    ms->is_single_mode = (ms->V < 2.4048255577) ? 1 : 0;

    if (ms->is_single_mode) {
        ms->N_modes = 1;
    } else {
        ms->N_modes = num_guided_modes(ms->V);
        if (ms->N_modes > 100) ms->N_modes = 100;  /* Cap for practicality */
    }

    ms->modes = (LPMode*)calloc((size_t)ms->N_modes, sizeof(LPMode));
    if (!ms->modes) return -1;

    /* Compute fundamental mode (LP_01) */
    compute_fundamental_mode(ms->V, fiber->core_radius,
                              wavelength_nm, fiber->n_core,
                              fiber->n_cladding, &ms->modes[0]);

    /* Additional modes for multi-mode fiber */
    for (int m = 2; m <= ms->N_modes && m <= 5; m++) {
        double U = solve_LP0m_mode(ms->V, m);
        if (U > 0.0 && U < ms->V) {
            int idx = m - 1;
            if (idx < ms->N_modes) {
                double W = sqrt(ms->V * ms->V - U * U);
                ms->modes[idx].l = 0;
                ms->modes[idx].m = m;
                ms->modes[idx].U = U;
                ms->modes[idx].W = W;
                ms->modes[idx].b = normalized_propagation_constant(U, ms->V);
                ms->modes[idx].n_eff = fiber->n_cladding
                                      + ms->modes[idx].b
                                      * (fiber->n_core - fiber->n_cladding);
                double k0 = 2.0 * M_PI / (wavelength_nm * 1e-6);
                ms->modes[idx].beta = k0 * ms->modes[idx].n_eff;
            }
        }
    }

    return 0;
}

/**
 * Free ModeSet memory.
 */
void modeset_free(ModeSet *ms)
{
    if (!ms) return;
    if (ms->modes) free(ms->modes);
    ms->modes = NULL;
    ms->N_modes = 0;
}

/* ========================================================================
 * Dispersion from Mode Analysis
 * ======================================================================== */

/**
 * Compute waveguide dispersion from mode solution.
 *
 * The total chromatic dispersion D = D_material + D_waveguide.
 *
 * D_waveguide = -(n_clad·Δ/c) · V·d^2(Vb)/dV^2
 *
 * where b = 1 - (U/V)^2 is the normalized propagation constant.
 */
double waveguide_dispersion(double V, double n_cladding, double delta,
                             double wavelength_nm)
{
    /* Numerical second derivative of V·b wrt V.
     * Using finite difference with ΔV = 0.01.
     */
    double dV = 0.01;

    /* Compute b(V), b(V+dV), b(V-dV) */
    double U0 = solve_LP0m_mode(V, 1);
    double U_plus  = solve_LP0m_mode(V + dV, 1);
    double U_minus = solve_LP0m_mode(V - dV, 1);

    if (U0 <= 0.0 || U_plus <= 0.0 || U_minus <= 0.0)
        return 0.0;

    double b0 = normalized_propagation_constant(U0, V);
    double Vb_0 = V * b0;

    double b_p = normalized_propagation_constant(U_plus, V + dV);
    double Vb_p = (V + dV) * b_p;

    double b_m = normalized_propagation_constant(U_minus, V - dV);
    double Vb_m = (V - dV) * b_m;

    /* V·d^2(Vb)/dV^2 ≈ V·(Vb_p - 2·Vb_0 + Vb_m) / dV^2 */
    double d2Vb = (Vb_p - 2.0 * Vb_0 + Vb_m) / (dV * dV);

    double c = 299792.458;  /* km/s → m/s */
    double lambda_m = wavelength_nm * 1e-9;
    double c_ms = c * 1e3;  /* km/s → m/s */

    /* D_wg = -(n_clad · Δ / c) · V · d^2(Vb)/dV^2  [s/(m·m)]
     * Convert to ps/(nm·km):
     *   1 s/(m^2) → divide by (c·1e3)·1e12·1e-9 = c·1e3·1e3
     * Wait, let me use the correct conversion.
     * D [ps/(nm·km)] = -(2πc/λ^2) · β2
     */
    return -(n_cladding * delta / c_ms) * V * d2Vb
           * 1e12 * 1e-9 * 1e-3;  /* s/m^2 → ps/(nm·km) */
}

/**
 * Material dispersion using Sellmeier equation for fused silica.
 *
 * n(λ) = sqrt(1 + Σ A_i·λ^2 / (λ^2 - B_i^2))
 *
 * D_m = -(λ/c) · d^2n/dλ^2  [ps/(nm·km)]
 */
double material_dispersion_silica(double wavelength_nm)
{
    /* Sellmeier coefficients for fused silica (Malitson, 1965) */
    double A[3] = {0.6961663, 0.4079426, 0.8974794};
    double B[3] = {0.0684043, 0.1162414, 9.896161};

    double lambda_um = wavelength_nm * 1e-3;

    double n2 = 1.0;
    for (int i = 0; i < 3; i++) {
        double lam2 = lambda_um * lambda_um;
        n2 += A[i] * lam2 / (lam2 - B[i] * B[i]);
    }
    double n = sqrt(n2);

    /* Numerical second derivative of n wrt λ */
    /* d^2n/dλ^2 at given wavelength */
    double h = 0.1;  /* nm */
    double lambda_p = wavelength_nm + h;
    double lambda_m = wavelength_nm - h;

    double lam_p_um = lambda_p * 1e-3;
    double lam_m_um = lambda_m * 1e-3;

    double n2_p = 1.0;
    double n2_m = 1.0;
    for (int i = 0; i < 3; i++) {
        n2_p += A[i] * lam_p_um * lam_p_um
                / (lam_p_um * lam_p_um - B[i] * B[i]);
        n2_m += A[i] * lam_m_um * lam_m_um
                / (lam_m_um * lam_m_um - B[i] * B[i]);
    }
    double n_p = sqrt(n2_p);
    double n_m = sqrt(n2_m);
    double d2n = (n_p - 2.0 * n + n_m) / (h * h * 1e-18);  /* per m^2 */

    double c = 299792458.0;
    double D_m = -(wavelength_nm * 1e-9 / c) * d2n * 1e12 * 1e-9 * 1e-3;

    return D_m;  /* ps/(nm·km) */
}

double total_chromatic_dispersion(double V, double n_cladding,
                                   double delta, double wavelength_nm)
{
    double D_m = material_dispersion_silica(wavelength_nm);
    double D_wg = waveguide_dispersion(V, n_cladding, delta, wavelength_nm);
    return D_m + D_wg;
}
