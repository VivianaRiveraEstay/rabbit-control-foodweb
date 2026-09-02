# Rabbit Control Food-Web Model

MATLAB code associated with the manuscript:

**“Coexistence and ecological collapse in a semi-arid food web model under varying levels of invasive European rabbit control”**

## Code author

**Viviana Rivera-Estay**

The MATLAB implementation, simulation scripts, and figure-generation code contained in this repository were developed by Viviana Rivera-Estay.

## Associated manuscript

**Authors:** Viviana Rivera-Estay, Adriana Acosta-Tovar, Isidora Ávila-Thieme, Patricia Gübelin, Francisca Mann-Vollrath, Javiera Chinga, Carlos Riquelme, and Jennifer Paola Correa-Cuadros.

This repository contains the MATLAB code used to perform the numerical simulations and generate the main figures presented in the manuscript.

## Model description

The model describes a simplified semi-arid food web composed of five interacting species:

- **U** — Native plant resource: *Quillaja saponaria*
- **V** — Invasive plant resource: *Vulpia* spp.
- **X** — Native herbivore: *Octodon degus*
- **Y** — Invasive herbivore: European rabbit (*Oryctolagus cuniculus*)
- **Z** — Native top predator: Culpeo fox (*Lycalopex culpaeus*)

European rabbit control is represented by the parameter `gamma`, which introduces an additional mortality term acting on the rabbit population.

The system of ordinary differential equations is implemented in:

`vivi.m`

All simulation and figure-generation scripts in this repository depend on this file.

## Requirements

The simulations were implemented in **MATLAB** and use the built-in `ode45` numerical solver.

No external MATLAB packages are required.

## Files

### `vivi.m`

Defines the system of five ordinary differential equations describing the food-web dynamics.

This file is required by all simulation scripts.

### `main_parameter_scan_a1_a2.m`

Generates **Figure 2** of the manuscript.

Explores long-term ecological outcomes across combinations of the native herbivore consumption rates `a1` and `a2` under different rabbit control intensities (`gamma`).

### `species_biomass_coexistence_region.m`

Generates **Figure 3** of the manuscript.

Evaluates the final biomass of each species within the full-coexistence region across the `(a1,a2)` parameter space and for different values of rabbit control intensity.

### `species_biomass_control_threshold.m`

Generates **Figure 4** of the manuscript.

Evaluates final species biomass along a gradient of rabbit control intensity and displays the control threshold identified in the analysis.

### `parameter_scan_b1_b2.m`

Generates **Figure 5** of the manuscript.

Explores ecological outcomes across combinations of the European rabbit consumption rates on the two plant resources (`b1` and `b2`) under different rabbit control intensities.

### `parameter_scan_c1_c2.m`

Generates **Figure 6** of the manuscript.

Explores ecological outcomes across combinations of the Culpeo fox predation rates on the native herbivore (`c1`) and European rabbit (`c2`) under different rabbit control intensities.

### `parameter_scan_a1_a2.m`

Additional parameter-scan script exploring ecological outcomes across the native herbivore consumption rates `a1` and `a2`.

## Running the simulations

1. Download or clone this repository.
2. Keep `vivi.m` in the same directory as the simulation scripts.
3. Open MATLAB and set the repository directory as the current working directory.
4. Run the desired figure or parameter-scan script.

Each simulation script can be executed independently, but all scripts require `vivi.m`.

For example, to reproduce Figure 2, run:

in **MATLAB**
main_parameter_scan_a1_a2
