# Course Alignment — Visible Light Communication (VLC)

Nine-university course mapping for VLC-specific topics.

## MIT (Massachusetts Institute of Technology)

| Course | Topic | VLC Module |
|--------|-------|-----------|
| **6.003** Signal Processing | IFFT/FFT, OFDM | `vlc_ofdm.c` |
| **6.450** Digital Communications | IM/DD modulation, BER analysis | `vlc_modulation.c`, `vlc_link.c` |
| **6.630** EM Waves | Lambertian radiation, Fresnel loss | `vlc_channel.c` |
| **6.973** Optical Comm (grad) | LED modeling, nonlinearity | `vlc_led.c` |

## Stanford University

| Course | Topic | VLC Module |
|--------|-------|-----------|
| **EE102A** Signal Processing | Fourier analysis, QAM mapping | `vlc_ofdm.c` |
| **EE359** Wireless Communications | MIMO channel, spatial multiplexing | `vlc_mimo.c` |
| **EE247** Optical Communication | PD responsivity, noise model | `vlc_led.c` |
| **EE292X** Cyber-Physical Systems | VLC for IoT | `vlc_link.c` (LiFi) |

## UC Berkeley

| Course | Topic | VLC Module |
|--------|-------|-----------|
| **EE123** Digital Signal Processing | FFT, OFDM, filter design | `vlc_ofdm.c` |
| **EE117** EM Waves & Optics | Radiometry, optical concentrator | `vlc_channel.c` |
| **EE290** Advanced Comm | MIMO-capacity, CSK | `vlc_mimo.c` |

## UIUC (University of Illinois)

| Course | Topic | VLC Module |
|--------|-------|-----------|
| **ECE 310** DSP | IFFT/FFT, cyclic prefix | `vlc_ofdm.c` |
| **ECE 459** Communications | OOK/PAM/VPPM, line codes | `vlc_modulation.c` |
| **ECE 451** EM Theory | Ray optics, reflectivity | `vlc_channel.c` |

## University of Michigan

| Course | Topic | VLC Module |
|--------|-------|-----------|
| **EECS 351** DSP | FFT, Hermitian symmetry | `vlc_ofdm.c` |
| **EECS 455** Communications | BER analysis, PRBS testing | `vlc_modulation.c` |
| **EECS 411** Microwave | MIMO, beam steering | `vlc_mimo.c` |

## Georgia Tech

| Course | Topic | VLC Module |
|--------|-------|-----------|
| **ECE 4270** DSP | OFDM, equalization | `vlc_ofdm.c` |
| **ECE 6601** Communications | Signal space, BER | `vlc_modulation.c` |
| **ECE 6350** Applied EM | Optical path loss | `vlc_channel.c` |

## TU Munich

| Course | Topic | VLC Module |
|--------|-------|-----------|
| **Signal Processing** | Transform techniques | `vlc_ofdm.c` |
| **Communications** | Modulation, coding | `vlc_modulation.c` |
| **High-Frequency Eng.** | Antenna theory → optical analogy | `vlc_channel.c` |

## ETH Zurich

| Course | Topic | VLC Module |
|--------|-------|-----------|
| **227-0427** Signal Processing | FFT/IFFT, filter banks | `vlc_ofdm.c` |
| **227-0436** Communications | Constellation design, coding | `vlc_modulation.c` |
| **227-0455** EM/Optics | Lambertian source, concentrator | `vlc_channel.c` |

## Tsinghua University (清华大学)

| Course | Topic | VLC Module |
|--------|-------|-----------|
| **信号与系统** (Signals & Systems) | Fourier, convolution | `vlc_ofdm.c` |
| **通信原理** (Comm Principles) | OOK, PAM, VPPM, BER | `vlc_modulation.c` |
| **电磁场** (EM Fields) | Radiation pattern, propagation | `vlc_channel.c` |
| **数字信号处理** (DSP) | FFT, OFDM | `vlc_ofdm.c` |

## Common Core Intersection

All nine programs share these VLC fundamentals:
1. **Optical propagation** — Lambertian radiation, path loss, reflectivity
2. **IM/DD modulation** — OOK, PAM, VPPM (IEEE 802.15.7)
3. **OFDM for VLC** — DCO-OFDM, ACO-OFDM, Hermitian symmetry
4. **MIMO-VLC** — Channel matrix, spatial multiplexing, CSK
5. **Noise analysis** — Shot noise, thermal noise, APD excess noise

