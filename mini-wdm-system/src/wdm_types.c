/**
 * wdm_types.c — WDM System Core Type Implementation (L1)
 *
 * Implements wavelength/frequency conversions, ITU-T grid computations,
 * CWDM wavelength lookup, and channel group initialization.
 *
 * References:
 *   - ITU-T G.694.1 (DWDM grid) and G.694.2 (CWDM grid)
 *   - Agrawal, "Fiber-Optic Communication Systems", 5th ed. (2021)
 */

#include "wdm_types.h"
#include <math.h>
#include <string.h>
#include <stdio.h>
#include <stdlib.h>

/* CWDM nominal wavelengths in nm (ITU-T G.694.2, 18 channels) */
const double CWDM_WAVELENGTHS_NM[18] = {
    1271.0, 1291.0, 1311.0, 1331.0, 1351.0, 1371.0,
    1391.0, 1411.0, 1431.0, 1451.0, 1471.0, 1491.0,
    1511.0, 1531.0, 1551.0, 1571.0, 1591.0, 1611.0
};

/* =========================================================================
 * Wavelength/Frequency Conversion
 * ========================================================================= */

double wdm_freq_to_wavelength(double freq_thz)
{
    /* λ (nm) = c (m/s) / f (THz) * 1e-3
     *        = 2.99792458e8 / (f * 1e12) * 1e9
     *        = 2.99792458e8 * 1e-3 / f
     *        = 299792.458 / f  [nm·THz / THz = nm]
     *
     * Check: f=193.10 THz → λ = 299792.458 / 193.10 ≈ 1552.52 nm ✓
     */
    if (freq_thz <= 0.0) return 0.0;
    return WDM_C0 / (freq_thz * 1.0e3);
}

double wdm_wavelength_to_freq(double wl_nm)
{
    /* f (THz) = c (nm·THz) / λ (nm)
     *         = (c [m/s] / 1e12 [Hz/THz]) / (λ [nm] / 1e9 [nm/m])
     *         = c * 1e-3 / λ
     *         = 299792.458 / λ  [nm·THz / nm = THz]
     *
     * Check: λ=1552.52 nm → f = 299792.458 / 1552.52 ≈ 193.10 THz ✓
     */
    if (wl_nm <= 0.0) return 0.0;
    return WDM_C0 / (wl_nm * 1.0e3);
}

/* =========================================================================
 * ITU-T DWDM Grid (G.694.1)
 * ========================================================================= */

double wdm_itu_dwdm_channel_freq(int channel_number, double spacing_thz)
{
    /* f_n = 193.10 + n * Δf  [THz]
     *
     * ITU-T G.694.1, Section 7:
     *   The reference frequency is 193.10 THz.
     *   Channels are spaced at multiples of the grid spacing.
     *   n is an integer (positive, zero, or negative).
     *
     * Example: spacing=0.100 THz (100 GHz), n=+1 → 193.20 THz (Ch. 24)
     *           spacing=0.050 THz (50 GHz), n=-1  → 193.05 THz
     */
    if (spacing_thz <= 0.0) return 0.0;
    return WDM_ANCHOR_FREQ_THZ + channel_number * spacing_thz;
}

int wdm_itu_channel_number(double freq_thz, double spacing_thz)
{
    /* Compute n = round((f - 193.10) / Δf)
     *
     * The nearest integer channel number that matches this frequency.
     * For flex grid, this uses the 6.25 GHz granularity.
     */
    if (spacing_thz <= 0.0) return 0;
    double n_exact = (freq_thz - WDM_ANCHOR_FREQ_THZ) / spacing_thz;
    return (int)round(n_exact);
}

/* =========================================================================
 * CWDM Wavelength Grid (G.694.2)
 * ========================================================================= */

double wdm_cwdm_wavelength(int channel_index)
{
    /* λ_n = 1271 + n*20  (nm) for n = 0..17
     *
     * ITU-T G.694.2:
     *   CWDM uses 18 wavelengths from 1271 nm to 1611 nm
     *   with 20 nm nominal spacing.
     *   Each channel has ±6-7 nm tolerance (varies by band).
     */
    if (channel_index < 0 || channel_index >= 18) return 0.0;
    return CWDM_WAVELENGTHS_NM[channel_index];
}

/* =========================================================================
 * DWDM Band Ranges (G.694.1)
 * ========================================================================= */

int wdm_band_wavelength_range(dwdm_band_t band,
                               double *wl_start_nm, double *wl_end_nm)
{
    if (!wl_start_nm || !wl_end_nm) return WDM_ERR_NULL_PTR;

    /* Band definitions per ITU-T and common industry practice.
     *
     * O-band (Original): 1260-1360 nm — zero-dispersion, legacy, access
     * E-band (Extended): 1360-1460 nm — water peak, rarely used
     * S-band (Short):    1460-1530 nm — short-wavelength DWDM
     * C-band (Conventional): 1530-1565 nm — lowest loss, primary DWDM band
     * L-band (Long):     1565-1625 nm — extended capacity
     * U-band (Ultra):     1625-1675 nm — maintenance, monitoring
     *
     * Reference: ITU-T G.Sup39, Optical system design
     */
    switch (band) {
        case DWDM_BAND_O: *wl_start_nm = 1260.0; *wl_end_nm = 1360.0; break;
        case DWDM_BAND_E: *wl_start_nm = 1360.0; *wl_end_nm = 1460.0; break;
        case DWDM_BAND_S: *wl_start_nm = 1460.0; *wl_end_nm = 1530.0; break;
        case DWDM_BAND_C: *wl_start_nm = 1530.0; *wl_end_nm = 1565.0; break;
        case DWDM_BAND_L: *wl_start_nm = 1565.0; *wl_end_nm = 1625.0; break;
        case DWDM_BAND_U: *wl_start_nm = 1625.0; *wl_end_nm = 1675.0; break;
        default: return WDM_ERR_INVALID_PARAM;
    }
    return WDM_OK;
}
