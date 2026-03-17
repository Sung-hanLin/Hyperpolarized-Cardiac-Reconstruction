# Hemodynamic Modeling and Phase-Resolved Reconstruction of Cardiac HP 13C MRS

This repository provides the MATLAB implementation for processing dynamic hyperpolarized [1-13C]pyruvate cardiac data using 1H cine and ECG timing.

> **⚠️ Data Privacy Notice:**
> To comply with strict institutional data privacy regulations (HIPAA/IRB) regarding the public sharing of raw human clinical datasets, the *in vivo* data files have been replaced with an in vivo-derived digital phantom (`Synthetic_Cardiac_Data.mat`). This synthetic dataset mathematically mimics the exact data structure, physiological heart rate variability, and signal kinetics of a real patient scan, allowing users to fully execute and validate the code without any missing dependencies.

## Repository Structure

### 1. `data/`
Contains the necessary datasets to run the scripts:
- `Synthetic_Cardiac_Data.mat`: The in vivo-derived digital phantom.
- `MRXCAT_cine_SA_20frames.mat`: Synthetic mask data for 1H cine volume extraction.

### 2. `scripts/`
Contains the primary executable scripts for analysis and simulation:
- `RUN_reconstruction.m`: The primary entry point. It performs multi-stage fitting to RV, LV, and systemic recirculation components and reconstructs signals at targeted cardiac phases (e.g., end-systole).
- `Generate_Figure2_and_SFigure1.m`: Reproduces **Figure 2** and **Supplementary Figure 1** from the manuscript, demonstrating the impact of heart rate variability on signal fidelity using a simulated digital phantom.
- `reproduce_figures_combined.m`: Visualizes the comparison between end-diastolic and end-systolic envelopes (similar to **Figure 7**).

### 3. `functions/`
Contains the backend helper functions:
- `fit_AIF_recirculation_Final_Fixed.m`: Robust multi-stage optimization algorithm.
- `reconstruct_signal_by_phase_SP.m`: Phase-adjustment and signal reconstruction logic.
- `simulate_hemodynamics.m`: Core hemodynamic simulation function.

## Key Features
- **Multi-Compartmental Modeling**: Separately parameterizes and fits first-pass (RV/LV) and systemic recirculation kinetics.
- **Volume-Guided Correction**: Uses subject-specific 1H cine continuous volume profiles to correct phase misalignment artifacts natively.
- **Robust Optimization**: Employs Trust-Region Reflective algorithms with constrained physiological bounds for reliable parameter estimation.

## Citation
Lin SH, et al. "Hemodynamic modeling and phase-resolved reconstruction of hyperpolarized cardiac 13C MRS using 1H cine and ECG timing." Magnetic Resonance in Medicine (2026).