/**
 * fiber_propagation.c — Optical Pulse Propagation via SSFM
 *
 * Implements the Symmetric Split-Step Fourier Method for solving
 * the Nonlinear Schrödinger Equation (NLSE) in optical fibers.
 *
 * ∂A/∂z + α/2·A + iβ2/2·∂²A/∂t² - β3/6·∂³A/∂t³ = iγ|A|²A
 *
 * Reference: Agrawal "Nonlinear Fiber Optics" (6th Ed), Ch. 2
 *            Sinkin et al., "Optimization of the Split-Step Fourier Method"
 *
 * L3: Mathematical structure — NLSE solved numerically
 * L5: Algorithm — SSFM with adaptive step control
 * L6: Canonical problem — Pulse propagation through dispersive/nonlinear fiber
 */

#include "../include/fiber_propagation.h"
#include "../include/fiber_types.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <complex.h>
#include <assert.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ---- Signal Allocation ------------------------------------------------- */

OpticalSignal *optical_signal_alloc(int N, double T_span)
{
    assert(N > 0 && N % 2 == 0);
    assert(T_span > 0.0);

    OpticalSignal *sig = (OpticalSignal*)calloc(1, sizeof(OpticalSignal));
    if (!sig) return NULL;

    sig->N     = N;
    sig->dt    = T_span / (double)N;
    sig->T_span = T_span;
    sig->samples = (ComplexField*)calloc((size_t)N, sizeof(ComplexField));
    if (!sig->samples) { free(sig); return NULL; }
    return sig;
}

void optical_signal_free(OpticalSignal *sig)
{
    if (!sig) return;
    if (sig->samples) free(sig->samples);
    free(sig);
}

/* ---- Pulse Initialization ----------------------------------------------- */

void optical_signal_set_gaussian(OpticalSignal *sig, double peak_power_mW,
                                  double fwhm_ps, double chirp,
                                  double center_wavelength_nm)
{
    assert(sig && sig->samples);
    /* fwhm → T0:  T0 = fwhm / (2·√(ln 2)) ≈ fwhm/1.665 */
    double T0   = fwhm_ps / 1.665109222;
    double P0   = peak_power_mW * 1e-3;  /* mW → W */
    double amp  = sqrt(P0);

    for (int i = 0; i < sig->N; i++) {
        double t = ((double)i - (double)sig->N / 2.0) * sig->dt;
        double env = amp * exp(-0.5 * (t*t) / (T0*T0));
        double phase = -0.5 * chirp * (t*t) / (T0*T0);
        sig->samples[i] = env * cexp(I * phase);
    }
    sig->power       = peak_power_mW;
    sig->peak_power  = peak_power_mW;
    sig->center_wavelength = center_wavelength_nm;
    sig->center_freq = 299792.458 / center_wavelength_nm; /* c [km/s]/nm → THz */
}

void optical_signal_set_supergaussian(OpticalSignal *sig, double peak_power_mW,
                                       double T0_ps, int m_order,
                                       double center_wavelength_nm)
{
    assert(sig && sig->samples);
    assert(m_order >= 1);

    double P0  = peak_power_mW * 1e-3;
    double amp = sqrt(P0);

    for (int i = 0; i < sig->N; i++) {
        double t = ((double)i - (double)sig->N / 2.0) * sig->dt;
        double arg = 0.5 * pow((t*t) / (T0_ps*T0_ps), (double)m_order);
        sig->samples[i] = amp * exp(-arg);
    }
    sig->power      = peak_power_mW;
    sig->peak_power = peak_power_mW;
    sig->center_wavelength = center_wavelength_nm;
    sig->center_freq = 299792.458 / center_wavelength_nm;
}

void optical_signal_set_sech(OpticalSignal *sig, double peak_power_mW,
                              double T0_ps, double center_wavelength_nm)
{
    assert(sig && sig->samples);

    double P0  = peak_power_mW * 1e-3;
    double amp = sqrt(P0);

    for (int i = 0; i < sig->N; i++) {
        double t = ((double)i - (double)sig->N / 2.0) * sig->dt;
        sig->samples[i] = amp / cosh(t / T0_ps);
    }
    sig->power      = peak_power_mW;
    sig->peak_power = peak_power_mW;
    sig->center_wavelength = center_wavelength_nm;
    sig->center_freq = 299792.458 / center_wavelength_nm;
}

/* ---- NLSE Context ------------------------------------------------------- */

NLSEContext *nlse_context_alloc(double alpha_db_per_km, double D_ps_nm_km,
                                 double S_slope, double gamma_per_W_km,
                                 double length_km, double step_km)
{
    NLSEContext *ctx = (NLSEContext*)calloc(1, sizeof(NLSEContext));
    if (!ctx) return NULL;

    /* dB/km → 1/km:  α_linear = α_dB / (10·log10(e)) = α_dB/4.343 */
    ctx->alpha  = alpha_db_per_km / 4.342944819;
    ctx->gamma  = gamma_per_W_km;

    /* D [ps/(nm·km)] → β2 [ps^2/km]:
     * β2 = -λ^2/(2πc) · D ≈ -D/1.2767 (at 1550nm for D in ps/nm/km → β2 in ps^2/km)
     */
    double lambda_nm = 1550.0;
    double c_kms     = 299792.458;  /* km/s */
    ctx->beta2  = -D_ps_nm_km * lambda_nm * lambda_nm / (2.0 * M_PI * c_kms);
    ctx->beta3  = S_slope * lambda_nm * lambda_nm * lambda_nm * lambda_nm
                  / (4.0 * M_PI * M_PI * c_kms * c_kms);
    /* Add the contribution from β2 change to β3 from D slope */
    /* β3 ≈ (λ^4/(4π^2c^2)) · S + (2λ^3/(2πc)) · D/c */
    ctx->beta3 += 2.0 * (D_ps_nm_km > 0 ? D_ps_nm_km : -D_ps_nm_km)
                  * lambda_nm * lambda_nm * lambda_nm
                  / (2.0 * M_PI * c_kms * c_kms);

    ctx->total_length = length_km;
    ctx->step_size    = step_km;
    ctx->N_steps      = (int)ceil(length_km / step_km);
    ctx->T_R          = 5.0;  /* fs, silica fiber */
    ctx->use_raman    = 0;
    ctx->use_self_steepening = 0;

    return ctx;
}

void nlse_context_free(NLSEContext *ctx)
{
    free(ctx);
}

void nlse_context_set_raman(NLSEContext *ctx, double T_R_fs)
{
    assert(ctx);
    ctx->T_R       = T_R_fs;
    ctx->use_raman = 1;
}

void nlse_context_set_steepening(NLSEContext *ctx, int enable)
{
    assert(ctx);
    ctx->use_self_steepening = enable;
}

/* ---- FFT Workspace ------------------------------------------------------ */

/**
 * Simple radix-2 Cooley-Tukey FFT (in-place, complex).
 *
 * This is a self-contained FFT implementation for the optical fiber module.
 * dir: 1 = forward, -1 = inverse (without 1/N scaling).
 *
 * Reference: Cooley & Tukey (1965), "An Algorithm for Machine Calculation
 *            of Complex Fourier Series"
 *
 * Complexity: O(N log N), in-place
 */
static int fft_radix2(ComplexField *x, int N, int dir)
{
    /* Bit-reversal permutation */
    int j = 0;
    for (int i = 1; i < N; i++) {
        int bit = N >> 1;
        while (j & bit) { j ^= bit; bit >>= 1; }
        j ^= bit;
        if (i < j) {
            ComplexField tmp = x[i];
            x[i] = x[j];
            x[j] = tmp;
        }
    }

    /* Butterfly operations */
    for (int len = 2; len <= N; len <<= 1) {
        double angle = 2.0 * M_PI * (double)dir / (double)len;
        ComplexField wlen = cexp(I * angle);
        for (int i = 0; i < N; i += len) {
            ComplexField w = 1.0 + 0.0*I;
            int half = len / 2;
            for (int k = 0; k < half; k++) {
                ComplexField u = x[i + k];
                ComplexField v = x[i + k + half] * w;
                x[i + k]       = u + v;
                x[i + k + half] = u - v;
                w *= wlen;
            }
        }
    }

    if (dir == -1) {
        for (int i = 0; i < N; i++)
            x[i] /= (double)N;
    }
    return 0;
}

FFTWorkspace *fft_workspace_alloc(int N, double dt)
{
    assert(N > 0 && (N & (N-1)) == 0);  /* Must be power of 2 */

    FFTWorkspace *ws = (FFTWorkspace*)calloc(1, sizeof(FFTWorkspace));
    if (!ws) return NULL;

    ws->N   = N;
    ws->dt  = dt;
    ws->time_domain = (ComplexField*)calloc((size_t)N, sizeof(ComplexField));
    ws->freq_domain = (ComplexField*)calloc((size_t)N, sizeof(ComplexField));
    ws->omega       = (ComplexField*)calloc((size_t)N, sizeof(ComplexField));
    ws->D_half_step = (ComplexField*)calloc((size_t)N, sizeof(ComplexField));

    if (!ws->time_domain || !ws->freq_domain ||
        !ws->omega || !ws->D_half_step) {
        fft_workspace_free(ws);
        return NULL;
    }

    /* Build angular frequency grid (FFT ordering, ω in rad/ps) */
    double df = 1.0 / ((double)N * dt);  /* Frequency resolution [THz] */
    for (int i = 0; i < N; i++) {
        double f;
        if (i <= N/2)
            f = (double)i * df;
        else
            f = ((double)i - (double)N) * df;
        /* f in THz → ω in rad/ps: ω = 2π·f */
        ws->omega[i] = 2.0 * M_PI * f;
    }

    return ws;
}

void fft_workspace_free(FFTWorkspace *ws)
{
    if (!ws) return;
    if (ws->time_domain) free(ws->time_domain);
    if (ws->freq_domain) free(ws->freq_domain);
    if (ws->omega) free(ws->omega);
    if (ws->D_half_step) free(ws->D_half_step);
    free(ws);
}

int fft_workspace_precompute_dispersion(FFTWorkspace *ws,
                                         double beta2, double beta3,
                                         double alpha, double dz)
{
    if (!ws) return -1;

    int N = ws->N;
    double half_dz = dz * 0.5;

    for (int i = 0; i < N; i++) {
        double om  = creal(ws->omega[i]);
        double om2 = om * om;
        double om3 = om2 * om;

        /* D̂(ω, Δz/2) = exp[ (i·β2·ω^2/2 + i·β3·ω^3/6 - α/2) · Δz/2 ] */
        double real_part = -alpha * half_dz * 0.5;
        double imag_part = (beta2 * om2 * 0.5 + beta3 * om3 / 6.0) * half_dz;

        ws->D_half_step[i] = exp(real_part) * cexp(I * imag_part);
    }
    return 0;
}

/* ---- Operators --------------------------------------------------------- */

void compute_dispersive_operator(ComplexField *D_op, int N,
                                  const ComplexField *omega,
                                  double beta2, double beta3,
                                  double alpha, double length)
{
    for (int i = 0; i < N; i++) {
        double w    = creal(omega[i]);
        double w2   = w * w;
        double w3   = w2 * w;
        double real = -alpha * 0.5 * length;
        double imag = (beta2 * w2 * 0.5 + beta3 * w3 / 6.0) * length;
        D_op[i] = exp(real) * cexp(I * imag);
    }
}

void apply_kerr_nonlinearity(ComplexField *A, int N,
                              double gamma, double dz)
{
    for (int i = 0; i < N; i++) {
        double intensity = creal(A[i]) * creal(A[i])
                         + cimag(A[i]) * cimag(A[i]);
        A[i] *= cexp(I * gamma * intensity * dz);
    }
}

void apply_raman_effect(ComplexField *A, int N,
                         double gamma, double T_R, double dt, double dz)
{
    /* Approximate Raman self-frequency shift via time-domain derivative.
     *
     * ∂A/∂z = i·γ·T_R · A · ∂|A|^2/∂t
     *
     * Discretize ∂|A|^2/∂t using central differences.
     */
    double *intensity = (double*)malloc((size_t)N * sizeof(double));
    double *dI_dt     = (double*)malloc((size_t)N * sizeof(double));
    if (!intensity || !dI_dt) {
        free(intensity); free(dI_dt);
        return;
    }

    for (int i = 0; i < N; i++) {
        intensity[i] = creal(A[i]) * creal(A[i]) + cimag(A[i]) * cimag(A[i]);
    }

    for (int i = 1; i < N-1; i++) {
        dI_dt[i] = (intensity[i+1] - intensity[i-1]) / (2.0 * dt);
    }
    dI_dt[0]   = (intensity[1] - intensity[0]) / dt;
    dI_dt[N-1] = (intensity[N-1] - intensity[N-2]) / dt;

    /* T_R is in fs, dt in ps → convert */
    double T_R_ps = T_R * 1e-3;
    for (int i = 0; i < N; i++) {
        A[i] *= cexp(I * gamma * T_R_ps * dI_dt[i] * dz);
    }

    free(intensity);
    free(dI_dt);
}

/* ---- Core Propagation -------------------------------------------------- */

int nlse_propagate(NLSEContext *ctx, OpticalSignal *sig, FFTWorkspace *ws)
{
    if (!ctx || !sig || !ws) return -1;
    if (sig->N != ws->N)    return -2;

    int N = sig->N;

    /* Precompute half-step dispersion operator */
    if (fft_workspace_precompute_dispersion(ws, ctx->beta2, ctx->beta3,
                                             ctx->alpha, ctx->step_size) != 0)
        return -3;

    double z = 0.0;
    double dz = ctx->step_size;

    for (int step = 0; step < ctx->N_steps; step++) {
        double remaining = ctx->total_length - z;
        if (remaining < dz) dz = remaining;
        if (dz < 1e-12) break;

        /* Step 1: Copy signal to workspace */
        memcpy(ws->time_domain, sig->samples,
               (size_t)N * sizeof(ComplexField));

        /* Step 2: FFT to frequency domain */
        memcpy(ws->freq_domain, ws->time_domain,
               (size_t)N * sizeof(ComplexField));
        fft_radix2(ws->freq_domain, N, 1);

        /* Step 3: Apply linear half-step D̂(ω, dz/2) */
        for (int i = 0; i < N; i++) {
            ws->freq_domain[i] *= ws->D_half_step[i];
        }

        /* Step 4: IFFT back to time domain for nonlinear step */
        memcpy(ws->time_domain, ws->freq_domain,
               (size_t)N * sizeof(ComplexField));
        fft_radix2(ws->time_domain, N, -1);

        /* Step 5: Apply Kerr nonlinearity over full Δz */
        apply_kerr_nonlinearity(ws->time_domain, N, ctx->gamma, dz);

        /* Step 5b: Raman effect (if enabled) */
        if (ctx->use_raman) {
            apply_raman_effect(ws->time_domain, N, ctx->gamma,
                               ctx->T_R, sig->dt, dz);
        }

        /* Step 6: FFT back to frequency domain */
        memcpy(ws->freq_domain, ws->time_domain,
               (size_t)N * sizeof(ComplexField));
        fft_radix2(ws->freq_domain, N, 1);

        /* Step 7: Apply second linear half-step */
        for (int i = 0; i < N; i++) {
            ws->freq_domain[i] *= ws->D_half_step[i];
        }

        /* Step 8: Final IFFT */
        fft_radix2(ws->freq_domain, N, -1);

        /* Copy result back to signal */
        memcpy(sig->samples, ws->freq_domain,
               (size_t)N * sizeof(ComplexField));

        z += dz;
    }

    /* Update power after propagation (accounting for attenuation) */
    double total_power = 0.0;
    for (int i = 0; i < N; i++) {
        total_power += creal(sig->samples[i]) * creal(sig->samples[i])
                     + cimag(sig->samples[i]) * cimag(sig->samples[i]);
    }
    sig->power = (total_power / (double)N) * 1000.0;  /* W → mW */
    /* Find peak power */
    double max_intensity = 0.0;
    for (int i = 0; i < N; i++) {
        double intensity = creal(sig->samples[i]) * creal(sig->samples[i])
                 + cimag(sig->samples[i]) * cimag(sig->samples[i]);
        if (intensity > max_intensity) max_intensity = intensity;
    }
    sig->peak_power = max_intensity * 1000.0;  /* W → mW */

    return 0;
}

int nlse_propagate_adaptive(NLSEContext *ctx, OpticalSignal *sig,
                             FFTWorkspace *ws, double phi_max)
{
    if (!ctx || !sig || !ws) return -1;
    if (sig->N != ws->N)    return -2;

    int N = sig->N;
    double z = 0.0;
    double dz_min = 1e-6;  /* Minimum step: 1 mm */

    while (z < ctx->total_length - 1e-12) {
        /* Estimate local peak power */
        double P_peak = 0.0;
        for (int i = 0; i < N; i++) {
            double intensity = creal(sig->samples[i]) * creal(sig->samples[i])
                     + cimag(sig->samples[i]) * cimag(sig->samples[i]);
            if (intensity > P_peak) P_peak = intensity;
        }

        /* Adaptive step: dz = φ_max / (γ · P_peak) */
        double dz = phi_max / (ctx->gamma * P_peak + 1e-20);
        if (dz > ctx->step_size) dz = ctx->step_size;
        if (dz < dz_min) dz = dz_min;

        double remaining = ctx->total_length - z;
        if (remaining < dz) dz = remaining;
        if (dz < 1e-12) break;

        /* Precompute dispersion operator for this step */
        fft_workspace_precompute_dispersion(ws, ctx->beta2, ctx->beta3,
                                             ctx->alpha, dz);

        /* Single SSFM step */
        memcpy(ws->time_domain, sig->samples,
               (size_t)N * sizeof(ComplexField));
        memcpy(ws->freq_domain, ws->time_domain,
               (size_t)N * sizeof(ComplexField));
        fft_radix2(ws->freq_domain, N, 1);

        for (int i = 0; i < N; i++)
            ws->freq_domain[i] *= ws->D_half_step[i];

        memcpy(ws->time_domain, ws->freq_domain,
               (size_t)N * sizeof(ComplexField));
        fft_radix2(ws->time_domain, N, -1);

        apply_kerr_nonlinearity(ws->time_domain, N, ctx->gamma, dz);
        if (ctx->use_raman)
            apply_raman_effect(ws->time_domain, N, ctx->gamma,
                               ctx->T_R, sig->dt, dz);

        memcpy(ws->freq_domain, ws->time_domain,
               (size_t)N * sizeof(ComplexField));
        fft_radix2(ws->freq_domain, N, 1);

        for (int i = 0; i < N; i++)
            ws->freq_domain[i] *= ws->D_half_step[i];

        fft_radix2(ws->freq_domain, N, -1);
        memcpy(sig->samples, ws->freq_domain,
               (size_t)N * sizeof(ComplexField));

        z += dz;
    }

    return 0;
}

/* ---- Pulse Characterization --------------------------------------------- */

double pulse_energy(const OpticalSignal *sig)
{
    if (!sig || !sig->samples) return 0.0;
    double E = 0.0;
    for (int i = 0; i < sig->N; i++) {
        double intensity = creal(sig->samples[i]) * creal(sig->samples[i])
                 + cimag(sig->samples[i]) * cimag(sig->samples[i]);
        E += intensity * sig->dt;  /* [W·ps] = [pJ] */
    }
    return E;  /* pJ */
}

double pulse_fwhm(const OpticalSignal *sig)
{
    if (!sig || !sig->samples) return 0.0;

    /* Find peak intensity */
    double I_max = 0.0;
    int ipeak = 0;
    for (int i = 0; i < sig->N; i++) {
        double intensity = creal(sig->samples[i]) * creal(sig->samples[i])
                 + cimag(sig->samples[i]) * cimag(sig->samples[i]);
        if (intensity > I_max) { I_max = intensity; ipeak = i; }
    }
    if (I_max == 0.0) return 0.0;

    double half = I_max * 0.5;
    /* Find left half-max point */
    double t1 = 0.0;
    for (int i = ipeak; i > 0; i--) {
        double intensity = creal(sig->samples[i]) * creal(sig->samples[i])
                 + cimag(sig->samples[i]) * cimag(sig->samples[i]);
        if (intensity <= half) {
            double I1 = creal(sig->samples[i+1]) * creal(sig->samples[i+1])
                      + cimag(sig->samples[i+1]) * cimag(sig->samples[i+1]);
            double t_a = ((double)i - (double)sig->N/2.0) * sig->dt;
            double t_b = ((double)(i+1) - (double)sig->N/2.0) * sig->dt;
            t1 = t_a + (t_b - t_a) * (half - I) / (I1 - I + 1e-20);
            break;
        }
    }
    /* Find right half-max point */
    double t2 = 0.0;
    for (int i = ipeak; i < sig->N - 1; i++) {
        double intensity = creal(sig->samples[i]) * creal(sig->samples[i])
                 + cimag(sig->samples[i]) * cimag(sig->samples[i]);
        if (intensity <= half) {
            double I0 = creal(sig->samples[i-1]) * creal(sig->samples[i-1])
                      + cimag(sig->samples[i-1]) * cimag(sig->samples[i-1]);
            double t_a = ((double)(i-1) - (double)sig->N/2.0) * sig->dt;
            double t_b = ((double)i - (double)sig->N/2.0) * sig->dt;
            t2 = t_a + (t_b - t_a) * (half - I0) / (intensity - I0 + 1e-20);
            break;
        }
    }
    return fabs(t2 - t1);  /* FWHM [ps] */
}

double pulse_rms_width(const OpticalSignal *sig)
{
    if (!sig || !sig->samples) return 0.0;

    /* Compute moments */
    double E  = 0.0;  /* Total energy */
    double t1 = 0.0;  /* First moment (center) */
    double t2 = 0.0;  /* Second moment */

    for (int i = 0; i < sig->N; i++) {
        double t = ((double)i - (double)sig->N / 2.0) * sig->dt;
        double intensity = creal(sig->samples[i]) * creal(sig->samples[i])
                 + cimag(sig->samples[i]) * cimag(sig->samples[i]);
        E  += intensity;
        t1 += t * intensity;
        t2 += t * t * intensity;
    }

    if (E < 1e-20) return 0.0;

    double t_avg = t1 / E;
    double sigma = sqrt(t2 / E - t_avg * t_avg);
    return sigma;  /* RMS width [ps] */
}

double time_bandwidth_product(const OpticalSignal *sig,
                               const OpticalSpectrum *spec)
{
    if (!sig || !spec) return 0.0;

    double rms_t = pulse_rms_width(sig);

    /* Compute RMS spectral width */
    double spec_E = 0.0;
    double f1 = 0.0;
    double f2 = 0.0;
    for (int i = 0; i < spec->N; i++) {
        double f = ((double)i - (double)spec->N / 2.0) * spec->df;
        double P = creal(spec->spectrum[i]) * creal(spec->spectrum[i])
                 + cimag(spec->spectrum[i]) * cimag(spec->spectrum[i]);
        spec_E += P;
        f1     += f * P;
        f2     += f * f * P;
    }
    if (spec_E < 1e-20) return 0.0;

    double f_avg = f1 / spec_E;
    double rms_f = sqrt(f2 / spec_E - f_avg * f_avg);

    return rms_t * rms_f;  /* Dimensionless TBP */
}

double pulse_chirp_estimate(const OpticalSignal *sig)
{
    if (!sig || !sig->samples || sig->N < 3) return 0.0;

    /* Estimate chirp by fitting phase to quadratic: φ(t) ≈ φ0 + δω·t + C·t^2/2
     * Extract phase at each point, unwrap, then fit.
     */
    double *phase = (double*)malloc((size_t)sig->N * sizeof(double));
    if (!phase) return 0.0;

    /* Find peak for alignment */
    double I_max = 0.0;
    int ipeak = 0;
    for (int i = 0; i < sig->N; i++) {
        double intensity = creal(sig->samples[i]) * creal(sig->samples[i])
                 + cimag(sig->samples[i]) * cimag(sig->samples[i]);
        if (intensity > I_max) { I_max = intensity; ipeak = i; }
    }

    /* Extract phase around peak (within FWHM) */
    double df = 0.0;
    int count = 0;
    /* Simple phase unwrap then linear regression on dφ/dt */
    double prev_phi = carg(sig->samples[ipeak]);
    for (int i = ipeak + 1; i < sig->N - 1 && count < 50; i++) {
        double intensity = creal(sig->samples[i]) * creal(sig->samples[i])
                 + cimag(sig->samples[i]) * cimag(sig->samples[i]);
        if (intensity < I_max * 0.1) break;
        double phi = carg(sig->samples[i]);
        /* Phase unwrap: keep within ±π of previous */
        while (phi - prev_phi > M_PI)  phi -= 2.0 * M_PI;
        while (phi - prev_phi < -M_PI) phi += 2.0 * M_PI;
        double t = ((double)i - (double)ipeak) * sig->dt;
        double dphi_dt = (phi - prev_phi) / sig->dt;
        df += dphi_dt;
        count++;
        prev_phi = phi;
    }
    free(phase);

    if (count == 0) return 0.0;
    /* Average chirp = second derivative ≈ slope of instantaneous freq */
    /* Return chirp parameter C where ω_inst = C·t */
    return fabs(df / (double)count) * sig->dt;
}

double pulse_papr_db(const OpticalSignal *sig)
{
    if (!sig) return 0.0;
    return 10.0 * log10(sig->peak_power / (sig->power + 1e-20));
}

void pulse_autocorrelation(const OpticalSignal *sig, double *acf, int N_lag)
{
    if (!sig || !acf) return;

    /* Intensity autocorrelation: G2(τ) = ∫ I(t)·I(t+τ) dt */
    for (int lag = 0; lag < N_lag; lag++) {
        double sum = 0.0;
        for (int i = 0; i < sig->N - lag; i++) {
            double I1 = creal(sig->samples[i]) * creal(sig->samples[i])
                      + cimag(sig->samples[i]) * cimag(sig->samples[i]);
            double I2 = creal(sig->samples[i + lag]) * creal(sig->samples[i + lag])
                      + cimag(sig->samples[i + lag]) * cimag(sig->samples[i + lag]);
            sum += I1 * I2;
        }
        acf[lag] = sum / (double)(sig->N - lag);
    }
}

/* ---- Spectral Analysis -------------------------------------------------- */

OpticalSpectrum *optical_spectrum_compute(const OpticalSignal *sig,
                                           FFTWorkspace *ws)
{
    if (!sig || !ws || sig->N != ws->N) return NULL;

    OpticalSpectrum *spec = (OpticalSpectrum*)calloc(1, sizeof(OpticalSpectrum));
    if (!spec) return NULL;

    spec->N = sig->N;
    spec->df = 1.0 / (sig->T_span);  /* Frequency resolution [THz] */
    spec->f_span = spec->df * (double)spec->N;
    spec->spectrum = (ComplexField*)calloc((size_t)spec->N,
                                            sizeof(ComplexField));
    if (!spec->spectrum) {
        free(spec);
        return NULL;
    }

    /* Copy signal to workspace and compute FFT */
    memcpy(ws->freq_domain, sig->samples,
           (size_t)sig->N * sizeof(ComplexField));
    fft_radix2(ws->freq_domain, sig->N, 1);

    memcpy(spec->spectrum, ws->freq_domain,
           (size_t)sig->N * sizeof(ComplexField));

    return spec;
}

void optical_spectrum_free(OpticalSpectrum *spec)
{
    if (!spec) return;
    if (spec->spectrum) free(spec->spectrum);
    free(spec);
}

void psd_from_spectrum(const OpticalSpectrum *spec, double *psd)
{
    if (!spec || !psd) return;
    for (int i = 0; i < spec->N; i++) {
        psd[i] = creal(spec->spectrum[i]) * creal(spec->spectrum[i])
               + cimag(spec->spectrum[i]) * cimag(spec->spectrum[i]);
    }
}

void optical_bandwidth(const OpticalSpectrum *spec,
                        double *bw_3dB, double *bw_10dB, double *bw_20dB)
{
    if (!spec) return;

    /* Find peak */
    double Pmax = 0.0;
    int ipeak = 0;
    for (int i = 0; i < spec->N; i++) {
        double P = creal(spec->spectrum[i]) * creal(spec->spectrum[i])
                 + cimag(spec->spectrum[i]) * cimag(spec->spectrum[i]);
        if (P > Pmax) { Pmax = P; ipeak = i; }
    }

    *bw_3dB  = 0.0;
    *bw_10dB = 0.0;
    *bw_20dB = 0.0;

    if (Pmax == 0.0) return;

    /* Count frequency bins above each threshold and multiply by df */
    double thresholds[3] = {Pmax * 0.5, Pmax * 0.1, Pmax * 0.01};
    int counts[3] = {0, 0, 0};

    for (int i = 0; i < spec->N; i++) {
        double P = creal(spec->spectrum[i]) * creal(spec->spectrum[i])
                 + cimag(spec->spectrum[i]) * cimag(spec->spectrum[i]);
        for (int t = 0; t < 3; t++) {
            if (P >= thresholds[t]) counts[t]++;
        }
    }
    *bw_3dB  = (double)counts[0] * spec->df;
    *bw_10dB = (double)counts[1] * spec->df;
    *bw_20dB = (double)counts[2] * spec->df;
}

double spectral_peak_offset(const OpticalSpectrum *spec)
{
    if (!spec || !spec->spectrum) return 0.0;

    double Pmax = 0.0;
    int ipeak = 0;
    for (int i = 0; i < spec->N; i++) {
        double P = creal(spec->spectrum[i]) * creal(spec->spectrum[i])
                 + cimag(spec->spectrum[i]) * cimag(spec->spectrum[i]);
        if (P > Pmax) { Pmax = P; ipeak = i; }
    }
    /* Return frequency offset relative to center */
    return ((double)ipeak - (double)spec->N / 2.0) * spec->df;
}

/* ---- Soliton Properties ------------------------------------------------- */

double soliton_order(double gamma, double peak_power,
                     double T0, double beta2)
{
    /* N^2 = γ·P0·T0^2 / |β2| */
    double N2 = gamma * peak_power * T0 * T0 / fabs(beta2);
    return sqrt(N2);
}

double soliton_period(double T0, double beta2)
{
    /* z0 = π·T0^2 / (2·|β2|) */
    return M_PI * T0 * T0 / (2.0 * fabs(beta2));
}

double soliton_peak_power(int N, double gamma, double T0, double beta2)
{
    /* P0 = N^2·|β2| / (γ·T0^2) */
    return (double)(N * N) * fabs(beta2) / (gamma * T0 * T0);
}

/* ---- Dispersion Compensation -------------------------------------------- */

double dcf_length_for_compensation(double L_smf, double D_smf,
                                    double D_dcf)
{
    /* L_DCF = -L_SMF · D_SMF / D_DCF */
    if (fabs(D_dcf) < 1e-12) return 0.0;
    return -L_smf * D_smf / D_dcf;
}

double residual_dispersion(double L_smf, double D_smf,
                            double L_dcf, double D_dcf,
                            double S_smf, double S_dcf,
                            double lambda, double lambda_zero)
{
    double residual_D  = L_smf * D_smf + L_dcf * D_dcf;
    double residual_S  = L_smf * S_smf + L_dcf * S_dcf;
    return residual_D + residual_S * (lambda - lambda_zero);
}

double slope_compensation_ratio(double S_smf, double S_dcf)
{
    if (fabs(S_dcf) < 1e-12) return 0.0;
    return -S_smf / S_dcf;
}
