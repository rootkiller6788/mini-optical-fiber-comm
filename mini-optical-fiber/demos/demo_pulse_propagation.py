#!/usr/bin/env python3
"""
demo_pulse_propagation.py — Optical pulse propagation visualization

Generates a simple visualization of Gaussian pulse evolution
through dispersive/nonlinear fiber using pre-computed data
from the C simulation output (ex1_soliton_propagation).

Usage:
  python3 demo_pulse_propagation.py  (requires matplotlib)
"""

import math
import sys

try:
    import matplotlib.pyplot as plt
    HAS_MPL = True
except ImportError:
    HAS_MPL = False

def gaussian_pulse(t, T0, chirp=0):
    """Analytical Gaussian pulse"""
    env = math.exp(-0.5 * (t/T0)**2)
    return env

def sech_pulse(t, T0):
    """Fundamental soliton shape"""
    return 1.0 / math.cosh(t / T0)

def broadened_gaussian(t, T0, z_LD, chirp=0):
    """Gaussian after dispersive propagation (linear regime)"""
    T1 = T0 * math.sqrt(1 + chirp**2 + z_LD**2)
    env = math.exp(-0.5 * (t/T1)**2)
    return env * (T0 / T1)**0.5

def main():
    print("=" * 50)
    print("  Optical Pulse Propagation Demo")
    print("=" * 50)

    T0 = 5.0   # ps
    t = [i * 0.5 - 100 for i in range(400)]

    # Initial pulses
    gauss_init = [gaussian_pulse(ti, T0) for ti in t]
    sech_init  = [sech_pulse(ti, T0) for ti in t]

    # After 2 dispersion lengths (linear)
    gauss_broad = [broadened_gaussian(ti, T0, 2.0) for ti in t]

    print(f"\nGaussian FWHM: {T0 * 2.355:.1f} ps (initial)")
    print(f"After 2·L_D: FWHM ≈ {T0 * 2.355 * math.sqrt(5):.1f} ps (broadened)")
    print(f"Broadening factor: {math.sqrt(5):.2f}x")

    if HAS_MPL:
        fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 5))

        ax1.plot(t, gauss_init, 'b-', label='Initial Gaussian')
        ax1.plot(t, gauss_broad, 'r--', label='After 2·L_D (linear)')
        ax1.set_xlabel('Time [ps]')
        ax1.set_ylabel('Intensity [a.u.]')
        ax1.set_title('Gaussian Pulse Broadening')
        ax1.legend()
        ax1.grid(True, alpha=0.3)

        ax2.plot(t, sech_init, 'g-', label='Fundamental Soliton (N=1)')
        ax2.set_xlabel('Time [ps]')
        ax2.set_ylabel('Intensity [a.u.]')
        ax2.set_title('Soliton (Shape-Preserving)')
        ax2.legend()
        ax2.grid(True, alpha=0.3)

        plt.tight_layout()
        plt.savefig('pulse_propagation_demo.png', dpi=100)
        print("\nSaved: pulse_propagation_demo.png")
        plt.show()
    else:
        print("\n(Install matplotlib for graphical output)")
        print("Pulse data available for plotting.")

    print("\n" + "=" * 50)
    print("  Demo complete.")
    print("=" * 50)

if __name__ == '__main__':
    main()
