#!/usr/bin/env python3
"""Plot EDFA gain spectrum and saturation curves (demo)."""
import math, sys

def gain_spectrum_demo():
    """Demonstrate Lorentzian gain spectrum for EDFA."""
    wavelengths_nm = [1520 + i for i in range(110)]
    sigma_peak = 5.5e-25
    lambda_peak = 1530.0
    fwhm = 25.0
    gains = []
    for wl in wavelengths_nm:
        delta = (wl - lambda_peak) * (wl - lambda_peak)
        half = (fwhm / 2.0) * (fwhm / 2.0)
        sigma = sigma_peak * half / (delta + half)
        g_db = sigma / sigma_peak * 30.0
        gains.append(g_db)
    print("Gain spectrum demo (peak gain ~30 dB at 1530 nm)")
    print(f"C-band gain ripple: {max(gains[10:90]) - min(gains[10:90]):.1f} dB")

def saturation_demo():
    """Demonstrate saturation behavior G(P_in) = G0/(1+P_in/P_sat)."""
    G0 = 100.0
    P_sat = 0.001
    print("\nSaturation curve demo (G0=20dB, P_sat=0dBm):")
    for p_in_dbm in range(-30, 11, 5):
        p_in = 10 ** ((p_in_dbm - 30) / 10)
        G = G0 / (1 + p_in / P_sat)
        G_db = 10 * math.log10(G)
        p_out_dbm = p_in_dbm + G_db
        print(f"  P_in={p_in_dbm:+3d} dBm, G={G_db:5.1f} dB, P_out={p_out_dbm:5.1f} dBm")

if __name__ == '__main__':
    gain_spectrum_demo()
    saturation_demo()
    print("\nDemo completed. Use the C library for full simulation.")
