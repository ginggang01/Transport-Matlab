# One-dimensional contaminant transport in saturated porous media

This MATLAB project reproduces the computed figures and numerical tables for the ACE635 final report. It compares contaminant migration under no sorption, linear, Langmuir and Freundlich equilibrium sorption using a one-dimensional advection–dispersion model.

## Reproduce the results

1. Download the repository using **Code → Download ZIP**, then extract it.
2. In MATLAB, set the **Current Folder** to the extracted directory containing `TransportFigures.m`.
3. Type the following command in the Command Window and press Enter.

```matlab
TransportFigures
```

Use base MATLAB R2020a or later. All inputs are defined in the script. Run the whole file to generate the figures and tables. The script creates a `results/` folder beside the script and writes 300 dpi PNG figures and CSV tables there. Re-running updates files with the same names.

## Report figures

| Report figure | Output in results/ | What to look for |
| --- | --- | --- |
| 1 | Fig01_Ogata_Banks.png | Numerical and analytical profiles for linear sorption at 36 months |
| 2(b) | Fig02b_Gaussian.png | Contaminant migration under different sorption models at 18 months |
| 3 | Fig03_Sorption.png | Concentration-dependent retardation and equilibrium sorption isotherms |
| 4 | Fig04_Refinement.png | Spatial and temporal refinement of the analytical verification case |
| 5 | Fig05_Inlet_concentration.png | Effect of inlet concentration on breakthrough at 5 m |
| 6 | Fig06_Hydraulic_sensitivity.png | Effects of velocity and dispersion on contaminant profiles |
| 7 | Fig07_Controlled_transport.png | Profiles at 300 months and breakthrough curves at 5 m |
| Hanford pulse | Fig08_Hanford_pulse.png | Response to a 5-hour uranium pulse for three reference retardation factors |
| A1 | FigA1_Freundlich.png | Effect of the Freundlich exponent on contaminant migration at 6 months |
| Section 5.2 supplement | Supplement_exponent.png | Breakthrough sensitivity to the Freundlich exponent at 5 m |

The published comparison panel in Figure 2(a) and the Hanford site map are external illustrations. The script generates the project's numerical comparison panel and Hanford pulse curves.

## Inputs and numerical checks

The baseline column is 10 m long with a 0.1 m grid and 0.02 month time step. Velocity is 0.1 m/month and dispersion is 0.1 m²/month. The three reactive cases share a reference retardation of 9.26446 at 1 kg/m³. Tables 4–7 and 9 are exported as CSV files. Breakthrough times are interpolated at the first threshold crossing. NaN indicates that a threshold was not reached during the simulation.

Expected 50% breakthrough times at 5 m are 41.49, 384.47, 425.80 and 650.24 months for no sorption, linear, Langmuir and Freundlich sorption, respectively. For the Hanford pulse, peak times are approximately 7.54, 45.86 and 801.43 hours at reference retardations of 1, 3.5 and 17.

The Figure 1 title omits the RMSE. For the 36-month linear case, the all-node calculation yields approximately 0.00364272 kg/m³. The report draft gives 0.00501016 kg/m³. The refinement CSV contains the computed values.
