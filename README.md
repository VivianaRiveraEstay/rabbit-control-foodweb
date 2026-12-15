
# Rabbit Control Food-Web Model

MATLAB code associated with the manuscript:

**“Coexistence and ecological collapse in a semi-arid food-web model under varying levels of invasive European rabbit control”**

## Code author

**Viviana Rivera-Estay**

The MATLAB implementation, simulation scripts, and figure-generation code contained in this repository were developed by Viviana Rivera-Estay.

## Associated manuscript

**Authors:** Viviana Rivera-Estay, Adriana Acosta-Tovar, M. Isidora Ávila-Thieme, Patricia Gübelin, Francisca Mann-Vollrath, Javiera Chinga, Carlos Riquelme, and Jennifer Paola Correa-Cuadros.

This repository contains the MATLAB code used to perform the numerical simulations, generate the main figures, and conduct the sensitivity analyses presented in the revised manuscript.

## Model description

The model describes a simplified semi-arid food web composed of five interacting species:

- **U** — Native plant resource: *Quillaja saponaria*
- **V** — Invasive plant resource: *Vulpia bromoides*
- **X** — Native herbivore: *Octodon degus*
- **Y** — Invasive herbivore: European rabbit (*Oryctolagus cuniculus*)
- **Z** — Native top predator: Culpeo fox (*Lycalopex culpaeus*)

European rabbit control is represented by the parameter `gamma`, which introduces an additional constant per capita mortality rate acting on the rabbit population.

The original model considers linear (Type I) functional responses and is implemented in:

`vivi.m`

An alternative model incorporating Holling Type II functional responses is provided in the `Sensitivity_analysis` directory.

## Requirements

The simulations were implemented in **MATLAB** and use the built-in `ode45` numerical solver.

## Main manuscript figures

### `vivi.m`

Defines the original system of five ordinary differential equations describing the food-web dynamics with Type I functional responses.

### `main_parameter_scan_a1_a2.m`

Generates **Figure 2** of the manuscript.

Explores long-term ecological outcomes across combinations of the native herbivore consumption rates `a1` and `a2` under different rabbit control intensities (`gamma`).

### `species_biomass_coexistence_region.m`

Generates **Figure 3** of the manuscript.

Evaluates the final biomass of each species within the full-coexistence region across the `(a1,a2)` parameter space and for different values of rabbit control intensity.

### `species_biomass_control_threshold.m`

Generates **Figure 4** of the manuscript.

Evaluates final species biomass along a gradient of rabbit control intensity and displays the fox extinction threshold identified in the analysis.

### `parameter_scan_b1_b2.m`

Generates **Figure 5** of the manuscript.

Explores ecological outcomes across combinations of the European rabbit consumption rates on the two plant resources (`b1` and `b2`) under different rabbit control intensities.

### `parameter_scan_c1_c2.m`

Generates **Figure 6** of the manuscript.

Explores ecological outcomes across combinations of the Culpeo fox predation rates on the native herbivore (`c1`) and European rabbit (`c2`) under different rabbit control intensities.

### `parameter_scan_a1_a2.m`

Additional parameter-scan script exploring ecological outcomes across the native herbivore consumption rates `a1` and `a2`.

## Sensitivity analysis

The directory [`Sensitivity_analysis`](./Sensitivity_analysis) contains the additional MATLAB scripts associated with Appendix B of the revised manuscript.

These analyses examine the existence and location of the fox extinction threshold under alternative functional responses and variations in model parameters.

| Appendix | Analysis | Figures |
|---|---|---|
| B.1 | Holling Type II functional responses and handling time | B.8–B.9 |
| B.2 | Trophic conversion efficiencies | B.10 |
| B.3 | Predator attack rates | B.11 |
| B.4 | Predator intrinsic mortality | B.12 |
| B.5 | Plant growth rates, carrying capacities, and competition coefficients | B.13 |
| B.6 | Herbivore attack rates and intrinsic mortality | B.14 |

The alternative model with Holling Type II functional responses is implemented in `vivisaturation.m`.

The sensitivity analyses in Appendices B.2–B.6 retain the original Type I functional responses.

Parameter baseline values, reference ranges, explored ranges, sources, and qualitative effects on the fox extinction threshold are summarized in Table S2.1 of Supplementary Material S2.

## Running the simulations

### Main manuscript figures

1. Download or clone this repository.
2. Keep `vivi.m` in the same directory as the original simulation scripts.
3. Open MATLAB and set the repository directory as the current working directory.
4. Run the desired figure or parameter-scan script.

For example, to reproduce Figure 2, run:

matlab
main_parameter_scan_a1_a2


### Sensitivity analyses

1. Open MATLAB.
2. Navigate to the `Sensitivity_analysis` directory.
3. Run the script corresponding to the desired sensitivity analysis.
4. Ensure that the required model functions are available in the current working directory or on the MATLAB path.

## Interpretation of the results

The rabbit control parameter and the corresponding fox extinction threshold should be interpreted within the assumptions of the model rather than as empirically validated management thresholds.

The sensitivity analyses illustrate how the location and existence of the extinction threshold depend on the functional responses, demographic parameters, and trophic interaction strengths considered.
