# Subsea permafrost evolution explained through pore-scale thermodynamics and fluid flow

This repository contains MATLAB scripts, model parameterisations and numerical simulation outputs associated with a two-dimensional multiphysical study of subsea permafrost evolution on the Canadian Beaufort Shelf.

## Repository structure

| Directory | Description |
| --- | --- |
| [`Code/`](Code/) | Glacial forcing, phase-change parameterisation and seismic velocity calculation. |
| [`Lithology_variations/`](Lithology_variations/) | Spatial parameterisations of physical properties and a script for their visualisation. |
| [`Results_PoreSize/`](Results_PoreSize/) | Simulation outputs with pore-size-dependent freezing temperatures. |
| [`Results_PoreSize_longCycle/`](Results_PoreSize_longCycle/) | Simulation outputs with pore-size effects under long-period glacial forcing. |
| [`Results_noPore/`](Results_noPore/) | Simulation outputs without pore-size-dependent freezing-point depression. |

## MATLAB scripts

### Glacial forcing and post-processing (`Code/`)

| File | Description |
| --- | --- |
| `ice_cycle.m` | Idealised periodic temperature and sea-level forcing. |
| `temperature_cycle.m` | Atmospheric temperature forcing based on a polynomial fit to the Vostok palaeotemperature record. |
| `water_cycle.m` | Sea-level forcing based on a polynomial fit. |
| `coefficient_temperature.mat`, `coefficient_water.mat` | Polynomial coefficients required by the corresponding forcing functions. |
| `marguin_T_Sa.m` | Estimation of residual liquid-water and maximum pore-ice saturations near the eutectic temperature. |
| `Seismic_velocity_model.m` | Calculation of seismic velocity from sediment, ice and water fractions. |

### Lithological parameterisations (`Lithology_variations/`)

| File | Description |
| --- | --- |
| `marguin_gauss.m` | Gaussian transitions between physical properties. |
| `marguin_permeability.m` | Horizontal and vertical intrinsic permeability, including a small additive regularisation term (10⁻¹⁹ m²) to prevent zero permeability. |
| `marguin_thermal_diffusivity.m` | Thermal conductivity, thermal diffusivity and volumetric heat capacity. |
| `marguin_salt_diffusivity.m` | Effective salt diffusivity and associated porosity exponents. |
| `marguin_pore_radius.m` | Pore radius and associated freezing-point shift. |
| `marguin_plot_physical_properties.m` | Two-dimensional visualisation of the physical properties. |

To visualise the physical properties, open MATLAB in the repository root and run:

cd Lithology_variations/marguin_plot_physical_properties

The prescribed pore-ice saturation, surface porosity and sediment layer geometry can be changed directly in the plotting script. See the Lithology_variations/README.md for more details.

## Numerical simulation outputs

The simulation outputs are stored in MATLAB `.mat` files. The available variables include temperature, salinity, pore-ice saturation, excess fluid pressure, porosity, horizontal and vertical fluid velocity, mesh geometry and time.

Large arrays are split into numbered files (`*_part00001.mat`, `*_part00002.mat`, etc.). Each part is loaded in numerical order and the original array dimensions are restored using the stored `taille_originale` metadata.

The reconstruction script `Files.m` is provided in each folder. Run it from the corresponding results directory. 

## Code availability and scope

The numerical framework was developed from the MATLAB finite-element codes accompanying Simpson (2017) (see references). The MATLAB scripts shared here include study-specific parameterisations and some post-processing procedures, together with numerical simulation outputs. The complete numerical solver is not included in this repository and is available from the corresponding author upon reasonable request.

## References

- Simpson, G. (2017). *Practical Finite Element Modeling in Earth Science Using Matlab*. John Wiley & Sons.
- Petit, J. R., et al. (1999). Climate and atmospheric history of the past 420,000 years from the Vostok ice core, Antarctica. *Nature*, 399, 429–436. https://doi.org/10.1038/20859
- Grant, K. M., et al. (2014). Sea-level variability over five glacial cycles. *Nature Communications*, 5, 5076. https://doi.org/10.1038/ncomms6076
- Cox, G. F. N., & Weeks, W. F. (1983). Equations for determining the gas and brine volumes in sea-ice samples. *Journal of Glaciology*, 29(102), 306–316. https://doi.org/10.3189/S0022143000008364

## License

This repository is distributed under the [Apache License 2.0](LICENSE). The original palaeoclimate and sea-level datasets are not redistributed here; refer to their original publications for access and applicable terms.

## Contact

Valentin Marguin — Polytechnique Montréal, Canada.

For questions regarding the model, scripts or simulation outputs, please contact the author or open an issue in this repository.
