# Gap Report: mini-optical-amplifier

## Missing Implementations (Priority Order)

### High Priority
None - all core L1-L6 knowledge areas are implemented.

### Medium Priority (L7-L8)
1. **Hybrid Raman/EDFA amplifier model** - Combined gain and NF model
2. **Gain-clamped SOA** - DFB/DBR grating feedback model
3. **Full C+L+S band EDFA** - Extended wavelength model
4. **Nonlinear fiber effects in amplifier chains** - SPM/XPM/FWM interaction
5. **Polarization mode dispersion (PMD) interaction** - With amplifier PDG

### Low Priority (L9)
1. **Bismuth-doped fiber amplifier** - O-band model
2. **Few-mode EDFA** - Mode-dependent gain model
3. **Phase-sensitive amplifier** - Squeezing and quantum noise
4. **AI/ML amplifier optimization** - Neural network gain prediction

### Technical Debt
- SOA carrier dynamics solver uses simplified iteration
- Raman solver lacks full shooting method for counter-pumping
- ASE propagation in Giles model does not store N2(z) profile
