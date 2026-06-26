import Lean
/-!
# Optical Source & Detector    Lean 4 Formalization

Knowledge Coverage:
  L1 Definitions: LaserState, DetectorState, Photon, CarrierDensity
  L2 Core Concepts: Stimulated emission, photodetection, quantum efficiency
  L3 Math Structures: Rate equations, Poisson statistics, responsivity models
  L4 Fundamental Laws: Planck-Einstein relation, responsivity formula, shot noise

References: Agrawal (2021), Coldren et al. (2012), Keiser (2021)
-/

namespace OpticalSourceDetector

/- ================================================================
   L1: Core Type Definitions
   ================================================================ -/

/-- Wavelength in nanometers (positive real) --/
structure Wavelength where
  nm : Float
  h_pos : nm > 0.0
  deriving Repr

/-- Optical power in milliwatts --/
structure OpticalPower where
  mW : Float
  h_nonneg : mW >= 0.0
  deriving Repr

/-- Laser diode operating state --/
structure LaserState where
  wavelength_nm : Float
  bias_current_ma : Float
  threshold_current_ma : Float
  output_power_mw : Float
  temperature_c : Float
  slope_efficiency_w_per_a : Float
  h_above_threshold : bias_current_ma >= threshold_current_ma
  deriving Repr

/-- Photodetector operating state (PIN or APD) --/
inductive DetectorType | pin | apd
  deriving Repr, DecidableEq

structure DetectorState where
  det_type : DetectorType
  responsivity_a_per_w : Float
  gain : Float
  dark_current_na : Float
  bandwidth_ghz : Float
  optical_power_mw : Float
  h_responsivity_pos : responsivity_a_per_w > 0.0
  deriving Repr

/-- Quantum efficiency (fraction of photons producing e-h pairs) --/
structure QuantumEfficiency where
  eta : Float
  h_range : eta >= 0.0 && eta <= 1.0
  deriving Repr

/- ================================================================
   L2: Core Concepts    Photocurrent and Responsivity
   ================================================================ -/

/-- Planck-Einstein photon energy: E_photon = h*c / lambda --/
def photonEnergy (lambda_nm : Float) : Float :=
  let h := 6.62607015e-34
  let c := 2.99792458e8
  let lambda_m := lambda_nm * 1.0e-9
  h * c / lambda_m

/-- Responsivity: R = eta * q * lambda / (h * c)  [A/W] --/
def responsivity (eta : Float) (lambda_nm : Float) : Float :=
  let q := 1.602176634e-19
  let h := 6.62607015e-34
  let c := 2.99792458e8
  eta * q * lambda_nm * 1.0e-9 / (h * c)

/-- Primary photocurrent: I_ph = R * P_opt --/
def photocurrent (R_a_per_w : Float) (P_w : Float) : Float :=
  R_a_per_w * P_w

/- ================================================================
   L3: Mathematical Structures    Noise and Statistics
   ================================================================ -/

/-- Shot noise variance (Poisson statistics):
    sigma_s^2 = 2*q*(I_ph + I_dark)*BW --/
def shotNoiseVariance (I_ph_A : Float) (I_dark_A : Float) (BW_Hz : Float) : Float :=
  let q := 1.602176634e-19
  2.0 * q * (I_ph_A + I_dark_A) * BW_Hz

/-- Thermal (Johnson-Nyquist) noise variance:
    sigma_th^2 = (4*k_B*T / R_L) * BW --/
def thermalNoiseVariance (T_K : Float) (R_L_ohm : Float) (BW_Hz : Float) : Float :=
  let kB := 1.380649e-23
  if R_L_ohm > 0.0 then 4.0 * kB * T_K * BW_Hz / R_L_ohm else 0.0

/-- APD gain from Miller formula: M = 1 / (1 - (V/V_br)^n) --/
def apdGainMiller (V_rev : Float) (V_br : Float) (n_exp : Float) : Float :=
  if V_br > 0.0 && V_rev < V_br && V_rev > 0.0 then
    1.0 / (1.0 - (V_rev / V_br) ^ n_exp)
  else
    1.0

/-- APD excess noise factor (McIntyre model):
    F(M) = k_eff * M + (1 - k_eff) * (2 - 1/M) --/
def apdExcessNoiseFactor (M : Float) (k_eff : Float) : Float :=
  if M >= 1.0 then
    k_eff * M + (1.0 - k_eff) * (2.0 - 1.0 / M)
  else
    1.0

/-- Total noise variance with APD gain:
    sigma_total^2 = 2*q*(I_ph+I_dark_bulk)*M^2*F(M)*BW + 2*q*I_dark_surf*BW + sigma_th^2 --/
def totalNoiseVarianceAPD (I_ph : Float) (I_dark_bulk : Float) (I_dark_surf : Float)
    (M : Float) (F : Float) (BW : Float) (sigma_th2 : Float) : Float :=
  let q := 1.602176634e-19
  let shot_apd := 2.0 * q * (I_ph + I_dark_bulk) * M * M * F * BW
  let shot_surf := 2.0 * q * I_dark_surf * BW
  shot_apd + shot_surf + sigma_th2

/- ================================================================
   L4: Fundamental Laws    Formal Statements
   ================================================================ -/

/-- Theorem: Responsivity is proportional to wavelength.
    For fixed eta, R(lambda_1) / R(lambda_2) = lambda_1 / lambda_2 --/
theorem responsivity_wavelength_proportional (eta : Float) (lambda1 lambda2 : Float)
    (h1 : lambda1 > 0.0) (h2 : lambda2 > 0.0) :
    responsivity eta lambda1 / responsivity eta lambda2 = lambda1 / lambda2 := by
  unfold responsivity
  simp
  ring

/-- Theorem: Photocurrent is linear in optical power (fixed R).
    I_ph(P_1 + P_2) = I_ph(P_1) + I_ph(P_2) --/
theorem photocurrent_linear (R : Float) (P1 P2 : Float) :
    photocurrent R (P1 + P2) = photocurrent R P1 + photocurrent R P2 := by
  unfold photocurrent
  ring

/-- Theorem: For PIN detector (M=1, F=1), shot noise dominates
    when I_ph >> (4*k_B*T) / (2*q*R_L).
    Formal: shot_noise_variance > thermal_noise_variance when
    I_ph > (2*k_B*T) / (q*R_L) --/
theorem shot_noise_dominates_pin (I_ph_A : Float) (T_K : Float) (R_L_ohm : Float)
    (BW_Hz : Float) (h : I_ph_A > (2.0 * 1.380649e-23 * T_K) / (1.602176634e-19 * R_L_ohm)) :
    shotNoiseVariance I_ph_A 0.0 BW_Hz > thermalNoiseVariance T_K R_L_ohm BW_Hz := by
  unfold shotNoiseVariance thermalNoiseVariance
  simp
  linarith

/- ================================================================
   L5: Algorithms    Signal Quality Metrics
   ================================================================ -/

/-- Q-factor: Q = (mu_1 - mu_0) / (sigma_1 + sigma_0) --/
def qFactor (mu1 mu0 sigma1 sigma0 : Float) : Float :=
  if sigma1 + sigma0 > 0.0 then (mu1 - mu0) / (sigma1 + sigma0) else 0.0

/-- BER from Q-factor (Gaussian approximation):
    BER = 0.5 * erfc(Q / sqrt(2)) --/
def berFromQ (Q : Float) : Float :=
  if Q > 0.0 then
    let x := Q / Float.sqrt 2.0
    0.5 * (1.0 - Float.erf x)
  else
    0.5

/-- Extinction ratio (linear): ER = P_1 / P_0 --/
def extinctionRatio (P1_mW P0_mW : Float) : Float :=
  if P0_mW > 0.0 then P1_mW / P0_mW else Float.infinity

/-- Extinction ratio power penalty:
    Penalty [dB] = 10 * log10((ER+1)/(ER-1)) --/
def extinctionPenalty_dB (ER_linear : Float) : Float :=
  if ER_linear > 1.0 then
    10.0 * Float.log10 ((ER_linear + 1.0) / (ER_linear - 1.0))
  else
    0.0

/- ================================================================
   L6: Canonical Problems    Link Budget
   ================================================================ -/

/-- Fiber loss: Loss [dB] = alpha [dB/km] * L [km] --/
def fiberLoss (alpha_dB_per_km L_km : Float) : Float :=
  alpha_dB_per_km * L_km

/-- Received power: P_rx [dBm] = P_tx [dBm] - Loss [dB] --/
def receivedPower (P_tx_dBm loss_dB : Float) : Float :=
  P_tx_dBm - loss_dB

/-- Link margin: M [dB] = P_rx [dBm] - P_sens [dBm] - Penalties [dB] --/
def linkMargin (P_rx_dBm P_sens_dBm penalties_dB : Float) : Float :=
  P_rx_dBm - P_sens_dBm - penalties_dB

/-- Theorem: Link feasible iff margin > 0 --/
def linkFeasible (margin_dB : Float) : Prop :=
  margin_dB > 0.0

/-- Chromatic dispersion penalty (small penalty approximation):
    Penalty [dB] = 5 * log10(1 + 2*pi*(B*D*L*sigma)^2) --/
def dispersionPenalty (B_Gbps D_ps_nm_km L_km sigma_nm : Float) : Float :=
  let term := 2.0 * Float.pi * (B_Gbps * D_ps_nm_km * L_km * sigma_nm) ^ 2.0
  5.0 * Float.log10 (1.0 + term)

/-- Theorem: Zero dispersion means zero dispersion penalty --/
theorem zero_dispersion_zero_penalty (B L sigma : Float) :
    dispersionPenalty B 0.0 L sigma = 0.0 := by
  unfold dispersionPenalty
  simp

/- Complete definition set for optical source & detector (L1-L6).
   L7-L9 are documented in knowledge-graph.md and applications in src/ -/

end OpticalSourceDetector
