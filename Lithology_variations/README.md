# Physical properties of the subsea permafrost model

**Author:** Valentin Marguin

## Description

This repository contains MATLAB functions used to define the spatial distribution
of physical properties in a two-dimensional numerical model of subsea permafrost on
the Canadian Beaufort Shelf. The functions account for sediment heterogeneity,
porosity and pore-ice saturation, where applicable. Gaussian functions are used to
describe transitions in physical properties within sedimentary layers.

A separate MATLAB script allows these properties to be visualised for a prescribed
ice saturation and surface porosity.

## Files

marguin_gauss.m : Gaussian function used to describe spatial variations in physical properties. 

marguin_permeability.m: Calculates horizontal and vertical intrinsic permeability (m²). Returns both regularised and unregularised permeability tensors. 

marguin_thermal_diffusivity.m: Calculates thermal diffusivity (m²/s), thermal conductivity (W/m/K) and volumetric heat capacity (J/m³/K). 

marguin_salt_diffusivity.m: Calculates horizontal and vertical effective salt diffusivity (m²/s) and the associated porosity exponents. 

marguin_pore_radius.m:  Defines pore radius (nm) and the associated freezing-point shift (°C). 

marguin_plot_physical_properties.m: Calculates and plots the spatial distribution of the physical properties in a 2D domain. 
