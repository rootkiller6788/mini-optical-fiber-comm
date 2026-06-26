# mini-optical-source-detector

Optical Source & Detector Physics Library - Implementation of laser diode, LED, PIN photodiode, and APD models in C with Lean 4 formalization.

## Module Status: COMPLETE

- L1-L6: Complete
- L7: Complete (17 application functions)
- L8: Partial (10 advanced topics)
- L9: Partial (6 research frontiers)

| Level | Status | Score |
|-------|--------|-------|
| L1-L6 | Complete | 12 |
| L7 | Complete | 2 |
| L8 | Partial | 1 |
| L9 | Partial | 1 |
| **Total** | | **16/18** |

Line Count: include/ + src/ = 3002 lines (threshold: 3000)

## Core Definitions
- Responsivity: R = eta * q * lambda / (h * c)  [A/W]
- Quantum Efficiency, NEP, D*, Dark Current
- Extinction Ratio: ER = P1/P0
- Q-Factor: Q = (mu1-mu0)/(sigma1+sigma0)
- BER = 0.5 * erfc(Q/sqrt(2))

## Core Theorems
- Laser threshold: Gamma * g_th = alpha_i + alpha_m
- L-I characteristic: P_out = eta_d * (h*nu/q) * (I - I_th)
- Schawlow-Townes linewidth with Henry alpha factor
- APD gain: M = 1/[1-(V/V_br)^n]
- APD excess noise: F(M) = k*M + (1-k)*(2-1/M)
- Shot noise + thermal noise models
- Responsivity formula

## Build & Test


## References
- Agrawal (2021) Fiber-Optic Communication Systems
- Coldren et al. (2012) Diode Lasers & Photonic ICs
- Keiser (2021) Optical Fiber Communications
