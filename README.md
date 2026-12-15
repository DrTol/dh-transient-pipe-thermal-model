# Transient Thermal Modelling of Buried District Heating Pipes in Python

**A physics-based, one-dimensional transient heat-transport model for a buried pre-insulated district-heating pipe, accounting for axial water transport, thermal inertia of the pipe materials, insulation and surrounding soil, and heat exchange with the undisturbed ground.**

The Python implementation is based on the **pipe element methodology described by Hálldór Pálsson** in *Methods for Planning and Operating Decentralized Combined Heat and Power Plants* (Risø-R-1185(EN), 2000), particularly pp. 60–69 [1]. The underlying method is attributed to Pálsson; this repository provides a Python implementation and an illustrative pipe-catalogue-based simulation by **Hakan İbrahim Tol**.

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.4225488.svg)](https://doi.org/10.5281/zenodo.4225488)
[![ko-fi](https://ko-fi.com/img/githubbutton_sm.svg)](https://ko-fi.com/F2F01JB1KE)

**Relevant topics:** district heating and cooling, transient pipe heat transfer, heat-transport delay, buried pre-insulated steel pipes, dynamic outlet temperature, water and pipe thermal inertia, ground heat loss, thermal resistance networks, and Python-based energy-system simulation.

> **Model scope:** This is a **single-pipe, fixed-flow, fixed-inlet-temperature example**, not a general-purpose district-heating network solver. The neighbouring supply or return pipe is represented through an approximate thermal interaction factor, not through its own transient state. The code has not been supplied with a separate automated validation suite; numerical and engineering checks are recommended before design or research-grade application.

## Contents

- [Overview](#overview)
- [Physical representation](#physical-representation)
- [Pipe geometry and material properties](#pipe-geometry-and-material-properties)
- [Thermal resistance model](#thermal-resistance-model)
- [Coupled energy-balance equations](#coupled-energy-balance-equations)
- [Spatial and temporal discretisation](#spatial-and-temporal-discretisation)
- [Exact numerical coefficients used in the code](#exact-numerical-coefficients-used-in-the-code)
- [Initial and boundary conditions](#initial-and-boundary-conditions)
- [How to use](#how-to-use)
- [Interpretation and verification](#interpretation-and-verification)
- [Assumptions and limitations](#assumptions-and-limitations)
- [License](#license)
- [Acknowledgements](#acknowledgements)
- [How to cite](#how-to-cite)
- [References](#references)

## Overview

In a district-heating pipe, a change in inlet-water temperature does not appear instantaneously at the outlet. The thermal response depends on the water residence time, heat exchanged with the steel carrier pipe, heat stored in the insulation and casing, and heat transferred to the surrounding ground.

A steady-state heat-loss model can estimate the eventual temperature decrease along a pipe under specified conditions. A **transient model** additionally follows the time-dependent response during startup, a temperature step, or a changing thermal boundary condition.

This repository models the temperature along one buried, pre-insulated steel pipe using an **axial element method**. The principal output is **pipe outlet-water temperature versus time**.

The model is especially relevant to illustrating three effects:

1. **Heat-transport delay:** a temperature change requires time to move along the pipe.
2. **Thermal inertia:** the water, steel, insulation/casing, and near-pipe soil exchange and store heat.
3. **Thermal attenuation:** the inlet-temperature disturbance is modified by heat exchange with the colder or warmer ground.

The underlying physical approach is described by Pálsson [1] and is consistent with the broader element-method family discussed in district-energy modelling literature [3]. Later studies also demonstrate the importance of pipe-wall and surrounding-material thermal inertia for transient district-heating calculations [4–6].

## Physical representation

### Three lumped thermal states at each axial location

The model divides the pipe into axial calculation points. At each point, three coupled temperatures are represented:

| State | Python array | Physical meaning |
| --- | --- | --- |
| Water and steel | <code>T_w</code> | One common temperature for the flowing water and carrier steel |
| Insulation and casing | <code>T_i</code> | One common temperature for the PUR insulation and PE casing lump |
| Disturbed ground | <code>T_g</code> | Temperature of a finite soil region surrounding the buried pipe |

The undisturbed ground is a prescribed external temperature, denoted **T<sub>gr</sub>** in the Python code, rather than a fourth dynamic state.

The water-plus-steel lump represents the strong thermal coupling between the flowing fluid and carrier pipe. Insulation and casing are combined into another thermal capacity, while a cylindrical region of nearby ground forms the third dynamic capacity.

This is a **reduced-order radial approximation**. It does not resolve a complete continuous radial temperature field or separate steel-water convective resistance.

### Axial transport

Only the water/steel state includes axial advective energy transport. Heat propagates from upstream to downstream along the discretised pipe.

The insulation and ground states have **local radial exchange**, but no explicit conduction between adjacent axial insulation or soil elements.

The assumed mass flow is positive in the direction from the inlet at axial index 0 toward the outlet at the last index. Reverse flow is not implemented through automatic boundary-condition switching.

## Pipe geometry and material properties

### Layer diameters

The four catalogue dimensions returned by <code>PipeCatalogue.LayerDiameters(DN, IS)</code> are:

| Symbol | Code name | Meaning | Unit |
| --- | --- | --- | --- |
| D<sub>w</sub> | <code>d_w</code> | Carrier-pipe inner diameter / water diameter | m |
| D<sub>s</sub> | <code>d_s</code> | Carrier-pipe outer diameter | m |
| D<sub>i</sub> | <code>d_i</code> | Outer diameter of the insulation, inside the casing | m |
| D<sub>m</sub> | <code>d_m</code> | Outer diameter of the PE casing | m |
| D<sub>g</sub> | <code>d_g</code> | Outer boundary of the modelled disturbed-ground region | m |

The code defines the disturbed-ground diameter by an **assumed multiplier**:

$$D_g=1.5D_m$$

This is a modelling choice, not a universal physical boundary for ground thermal disturbance.

### Pipe catalogue

The bundled <code>PipeCatalogue.py</code> supplies historical **LOGSTOR pre-insulated single-steel-pipe dimensions**, referencing the 2018.12 catalogue [2].

Available nominal diameters are:

<code>DN20, DN25, DN32, DN40, DN50, DN65, DN80, DN100, DN125</code>.

The insulation series parameter <code>IS</code> accepts:

- <code>1</code>: smaller insulation thickness;
- <code>2</code>: intermediate insulation thickness;
- <code>3</code>: larger insulation thickness.

All four diameters are converted from catalogue millimetres to **metres** in the catalogue function.

The values should be verified against current manufacturer specifications for a real design case.

### Material data in the example

The example uses constant thermophysical properties:

| Material | Density ρ [kg/m³] | Heat capacity cₚ [J/(kg·K)] | Thermal conductivity k [W/(m·K)] |
| --- | ---: | ---: | ---: |
| Water | 997 | 4,200 | Not separately used |
| Steel carrier pipe | 7,900 | 502.5 | Not separately used |
| PUR insulation | 30 | 133 | 0.027 |
| PE casing | 944 | 2,250 | 0.43 |
| Soil | 1,400 | 1,103 | 1.6 |

The water and steel conductivities are absent because the model assumes a common water-steel temperature. The source does not vary density, heat capacity, or insulation conductivity with temperature.

## Thermal resistance model

The model uses radial thermal resistances expressed **per unit pipe length**, with units **K·m/W**. The thermal conductance of an axial element of length Δx is subsequently obtained by dividing the element length by the corresponding resistance.

### Insulation and casing resistance

The radial conduction resistance of a cylindrical layer per unit length is:

$$R'=\frac{\ln(D_{out}/D_{in})}{2\pi k}$$

The code combines the insulation and PE casing in:

$$R_i=\frac{\ln(D_i/D_s)}{2\pi k_i}+\frac{\ln(D_m/D_i)}{2\pi k_m}$$

where k<sub>i</sub> and k<sub>m</sub> are insulation and casing conductivities.

### Ground resistance

The example uses an effective burial depth:

$$H_{eff}=S_d+0.0685k_g$$

where S<sub>d</sub> is the prescribed burial depth and k<sub>g</sub> is soil conductivity. The coefficient 0.0685 is part of the inherited empirical effective-depth expression and carries the units needed for dimensional consistency.

The ground resistance is:

$$R_g=\frac{1}{2\pi k_g}\ln\left(\frac{4H_{eff}}{D_m}\right)$$

The boundary is represented by a homogeneous soil with constant conductivity and an undisturbed ground temperature T<sub>gr</sub>.

### Intermediate radial resistances

The code subdivides the overall thermal path into water/steel-to-insulation, insulation-to-disturbed-ground, and disturbed-ground-to-remote-ground links.

The water/steel-to-insulation resistance is:

$$R_{wi}=\frac{1}{2\pi k_i}\ln\left(\frac{1+D_m/D_s}{2}\right)$$

The disturbed-ground-to-surroundings resistance is:

$$R_{gu}=\frac{1}{2\pi k_g}\ln\left[\frac{4H_{eff}}{D_m+D_g}+\sqrt{\left(\frac{4H_{eff}}{D_m+D_g}\right)^2-1}\right]$$

The intermediate insulation-to-ground resistance is determined by difference:

$$R_{ig}=R_i+R_g-R_{wi}-R_{gu}$$

These expressions reproduce the **specific resistance partition used in the code**; they are not presented as a general derivation for every pipe geometry.

All logarithm and square-root arguments must be physically admissible, and the resulting link resistances should be checked for positivity before simulation.

### Approximate thermal interaction between parallel supply and return pipes

The source includes a mutual ground resistance:

$$R_h=\frac{1}{4\pi k_g}\ln\left[1+\left(\frac{2H_{eff}}{S_c}\right)^2\right]$$

where S<sub>c</sub> is the pipe separation entered in the model.

The correction depends on the assumed nominal supply and return temperature differences from undisturbed ground:

$$\Delta T_s=T_s-T_{gr}$$

$$\Delta T_r=T_r-T_{gr}$$

For a simulated supply pipe:

$$\gamma=\frac{\Delta T_r}{\Delta T_s}$$

For a simulated return pipe:

$$\gamma=\frac{\Delta T_s}{\Delta T_r}$$

The model then calculates:

$$\theta=(R_i+R_g)\frac{R_i+R_g-\gamma R_h}{(R_i+R_g)^2-R_h^2}$$

This **θ is a thermal-interaction correction factor**, not a time-integration parameter. It modifies the effective radial conductances:

$$h_{wi}=\frac{\Delta x\,\theta}{R_{wi}}$$

$$h_{ig}=\frac{\Delta x\,\theta}{R_{ig}}$$

$$h_{gu}=\frac{\Delta x\,\theta}{R_{gu}}$$

Each h has units **W/K** for one axial element.

**Important scope distinction:** only one pipe is dynamically simulated. The second pipe's influence is represented through constant nominal temperatures in γ and the resulting correction factor θ. The script does **not** solve a separate transient temperature field for both supply and return pipes.

## Coupled energy-balance equations

### Element heat capacities

For an axial element of length Δx, the code combines fluid and steel thermal capacities:

$$C_{ws}=\frac{\pi\Delta x}{4}\left[D_w^2\rho_wc_{p,w}+(D_s^2-D_w^2)\rho_sc_{p,s}\right]$$

The insulation and casing thermal capacity is:

$$C_i=\frac{\pi\Delta x}{4}\left[(D_i^2-D_s^2)\rho_ic_{p,i}+(D_m^2-D_i^2)\rho_mc_{p,m}\right]$$

The disturbed-ground thermal capacity is:

$$C_g=\frac{\pi\Delta x}{4}(D_g^2-D_m^2)\rho_gc_{p,g}$$

All three capacities have units **J/K**.

### Water and steel energy balance

For axial point j, an idealized semi-discrete energy balance is:

$$C_{ws}\frac{dT_{w,j}}{dt}=\dot{m}c_{p,w}(T_{w,j-1}-T_{w,j})-h_{wi}(T_{w,j}-T_{i,j})$$

The first right-hand term transports heat from the upstream axial point; the second exchanges heat with the local insulation/casing state.

### Insulation and casing energy balance

The middle thermal state exchanges heat with the water/steel region and disturbed ground:

$$C_i\frac{dT_{i,j}}{dt}=h_{wi}(T_{w,j}-T_{i,j})-h_{ig}(T_{i,j}-T_{g,j})$$

### Disturbed-ground energy balance

The ground element exchanges heat with the insulation/casing region and the prescribed undisturbed ground:

$$C_g\frac{dT_{g,j}}{dt}=h_{ig}(T_{i,j}-T_{g,j})-h_{gu}(T_{g,j}-T_{gr})$$

These three equations constitute the central **three-state, axially distributed thermal model**. They describe advective energy transfer along the water path and radial thermal storage/transfer in the surrounding layers.

## Spatial and temporal discretisation

### Axial mesh

For pipe length L and N<sub>s</sub> calculation points, the code uses:

$$\Delta x=\frac{L}{N_s-1}$$

The arrays have shape:

~~~text
(n_s, n_t + 1)
~~~

The first axis represents axial position and the second represents time.

The first water point is the prescribed inlet boundary. The last water point is the simulated pipe outlet.

**Mesh interpretation:** Δx is the distance between axial points. The existing code assigns the same full-element capacity C to each array point, including endpoints, rather than using half-cell endpoint masses. This convention should be considered when checking total stored energy or comparing different meshes.

### Time integration strategy

The original README referred generally to an "implicit" scheme. The actual Python update is more specific:

- **axial upstream advection is evaluated explicitly** from the preceding time level;
- **radial exchange among water/steel, insulation, and soil is coupled implicitly** within each time step;
- the resulting local algebraic system is solved by substitution;
- the code uses a fixed Δt and does not automatically determine a stable or converged time step.

Thus, the scheme is best described as an **explicit-advection / implicit-radial-exchange element method**, not a fully implicit solution of the axial PDE.

### Code's mixed discrete equations

Let the superscript n denote the previous time step. The water/steel update follows:

$$\frac{C_{ws}}{\Delta t}(T_{w,j}^{n+1}-T_{w,j}^n)=\dot{m}c_{p,w}(T_{w,j-1}^{n}-T_{w,j}^{n})-h_{wi}(T_{w,j}^{n+1}-T_{i,j}^{n+1})$$

The insulation/casing update is:

$$\frac{C_i}{\Delta t}(T_{i,j}^{n+1}-T_{i,j}^{n})=h_{wi}(T_{w,j}^{n+1}-T_{i,j}^{n+1})-h_{ig}(T_{i,j}^{n+1}-T_{g,j}^{n+1})$$

The disturbed-ground update is:

$$\frac{C_g}{\Delta t}(T_{g,j}^{n+1}-T_{g,j}^{n})=h_{ig}(T_{i,j}^{n+1}-T_{g,j}^{n+1})-h_{gu}(T_{g,j}^{n+1}-T_{gr})$$

The code evaluates these relations using a directly expanded algebraic update for the three temperatures, as documented next.

## Exact numerical coefficients used in the code

The numerical coefficients make the link between the governing energy balances and the Python implementation transparent.

### Water/steel coefficients

$$A_w=\frac{\dot{m}c_{p,w}\Delta t}{C_{ws}}$$

$$B_w=\frac{h_{wi}\Delta t}{C_{ws}}$$

$$C_w=1+B_w$$

### Ground coefficients

$$A_g=\frac{h_{ig}\Delta t}{C_g}$$

$$B_g=\frac{h_{gu}\Delta t}{C_g}$$

$$C_g^{\ast}=1+A_g+B_g$$

The starred coefficient C<sub>g</sub>* is named <code>Cg</code> in the script and should be distinguished from the ground heat capacity C<sub>g</sub>.

### Insulation coefficients

$$A_i=\frac{h_{wi}\Delta t}{C_i}$$

$$B_i=\frac{h_{ig}\Delta t}{C_i}$$

$$C_i^{\ast}=1+A_i-\frac{A_iB_w}{C_w}+B_i-\frac{B_iA_g}{C_g^{\ast}}$$

The auxiliary coefficient C<sub>i</sub> (marked with an asterisk) is named <code>Ci</code> in the Python script. It is **dimensionless** and must not be confused with the insulation/casing heat capacity C<sub>i</sub> [J/K].

### Update equations

For a compact presentation of the exact implementation, first define two known quantities from the **previous time step**:

$$U_{w,j}^{n}=(1-A_w)T_{w,j}^{n}+A_wT_{w,j-1}^{n}$$

$$U_{g,j}^{n}=T_{g,j}^{n}+B_gT_{gr}$$

The insulation/casing temperature is solved first:

$$T_{i,j}^{n+1}=\frac{T_{i,j}^{n}+(A_i/C_w)U_{w,j}^{n}+(B_i/C_g^{\ast})U_{g,j}^{n}}{C_i^{\ast}}$$

The water/steel temperature is updated next:

$$T_{w,j}^{n+1}=\frac{U_{w,j}^{n}+B_wT_{i,j}^{n+1}}{C_w}$$

Finally, the disturbed-ground temperature is updated:

$$T_{g,j}^{n+1}=\frac{U_{g,j}^{n}+A_gT_{i,j}^{n+1}}{C_g^{\ast}}$$

The quantities U<sub>w,j</sub> and U<sub>g,j</sub> are **documentation-only abbreviations**, not additional stored Python variables. Substituting their definitions yields the exact expanded update expressions in <code>ThermalPipeModel.py</code>. The axial advection terms use the **previous-step upstream water temperature**.

### Courant and numerical-diffusion considerations

An advective Courant number based on fluid residence time in one axial interval is:

$$Co=\frac{u\Delta t}{\Delta x}=\frac{\dot{m}\Delta t}{\rho_wA_w^{pipe}\Delta x}$$

where the water-flow cross-section is:

$$A_w^{pipe}=\frac{\pi D_w^2}{4}$$

To avoid confusing the area with the numerical coefficient A<sub>w</sub>, the superscript "pipe" is used here.

Because the code combines water and steel into one thermal capacitance, its numerical advection coefficient A<sub>w</sub> is not exactly the fluid-only Courant number.

For reliable explicit upstream advection, investigate time steps satisfying **Co ≤ 1**, as well as mesh/time-step refinement. Small Courant numbers can also increase **numerical diffusion** for a first-order upwind scheme. The code contains no automated Courant-number check.

## Initial and boundary conditions

### Water/steel

The inlet temperature is prescribed at the first axial point:

$$T_{w,0}(t)=T_{inlet}$$

At startup, water/steel temperatures in the remaining pipe are initialized from <code>T_init</code>. The inlet node is set to the imposed inlet temperature at all times.

### Insulation/casing

The example initializes insulation/casing temperatures to:

$$T_i(x,0)=T_{init}-1^\circ\mathrm{C}$$

The first insulation axial point is assigned the temperature of the next point at each subsequent time step, representing a simple zero-gradient axial boundary assignment:

$$T_{i,0}^{n+1}=T_{i,1}^{n+1}$$

### Disturbed ground

The disturbed-ground region begins at:

$$T_g(x,0)=T_{gr}+3^\circ\mathrm{C}$$

The external undisturbed-ground temperature T<sub>gr</sub> remains constant throughout the simulation.

All temperature differences in the equations use a consistent temperature scale; the source arrays are expressed in degrees Celsius.

## How to use

### Installation

Clone the repository:

~~~bash
git clone https://github.com/DrTol/dh-transient-pipe-thermal-model.git
cd dh-transient-pipe-thermal-model
~~~

Install the Python dependencies:

~~~bash
python -m pip install numpy matplotlib
~~~

Run:

~~~bash
python ThermalPipeModel.py
~~~

The script displays a plot of **pipe outlet temperature versus simulation time**. It does not require SciPy or an external numerical solver.

### Repository files

| File | Description |
| --- | --- |
| [ThermalPipeModel.py](ThermalPipeModel.py) | Main model, parameters, discrete solution and outlet-temperature plot |
| [PipeCatalogue.py](PipeCatalogue.py) | Historical LOGSTOR diameter and insulation-series data |
| [LICENSE](LICENSE) | CC0 1.0 Universal dedication |
| [README.md](README.md) | Methodology and usage guide |

### Main example inputs

The script is configured by editing parameters near the top of <code>ThermalPipeModel.py</code>.

| Variable | Meaning | Example |
| --- | --- | --- |
| <code>pipe</code> | Pipe used in thermal interaction factor | <code>'supply'</code> |
| <code>DN</code> | Nominal pipe size | 20 |
| <code>IS</code> | Insulation series | 1 |
| <code>T_s</code> | Nominal supply temperature for correction factor | 70 °C |
| <code>T_r</code> | Nominal return temperature for correction factor | 40 °C |
| <code>T_gr</code> | Undisturbed ground temperature | 10 °C |
| <code>lPipe</code> | Pipe length | 15 m |
| <code>mFlow</code> | Water mass-flow rate | 0.01 kg/s |
| <code>T_init</code> | Initial water/steel temperature | 40 °C |
| <code>T_inlet</code> | Fixed inlet-water temperature | 70 °C |
| <code>n_s</code> | Axial calculation points | 10 |
| <code>delta_t</code> | Time step | 1 s |
| <code>n_t</code> | Simulation steps | 10,000 |

The resulting simulated duration is:

$$t_{end}=n_t\Delta t=10000\ \mathrm{s}$$

which is approximately 2.78 hours.

### Geometry and soil assumptions

Additional source parameters include:

- <code>S_d = 1.0</code> m: prescribed burial-depth parameter;
- <code>S_c = 0.15</code> m: pipe-separation parameter in the pair interaction;
- <code>d_g = 1.5*d_m</code>: disturbed-ground diameter multiplier.

The correction factor requires meaningful supply, return, and ground temperatures. Avoid cases with zero denominators in γ or the θ expression.

### Output

The principal temperature arrays are:

- <code>T_w</code>: water/steel temperature field [°C];
- <code>T_i</code>: insulation/casing temperature field [°C];
- <code>T_g</code>: disturbed-ground temperature field [°C].

All have shape <code>(n_s, n_t + 1)</code>.

The plotted outlet temperature is the last axial water/steel node:

~~~python
T_outlet = T_w[-1, :]
~~~

The corresponding time vector is:

~~~python
t_plot = np.arange(n_t + 1) * delta_t
~~~

The script plots the outlet series but does **not** automatically export data to CSV or Excel. Users who require exported data can add post-processing separately.

### Recommended analyses

The model can support illustrative comparisons of:

- DN and insulation-series selections;
- short and long pipe sections;
- mass-flow effects on arrival time and temperature attenuation;
- influence of initial pipe temperatures;
- sensitivity to soil conductivity and thermal capacity;
- influence of axial and temporal resolution;
- the approximate interaction between neighbouring pipes.

For scientific comparisons, hold all other model parameters fixed and document the full scenario setup.

## Interpretation and verification

### Temperature propagation delay

The approximate advection-only residence time of water is:

$$t_{adv}=\frac{L}{u}=\frac{\rho_wA_w^{pipe}L}{\dot{m}}$$

This provides a useful order-of-magnitude reference for the time at which an inlet-temperature change should affect the outlet.

The actual model response is modified by steel thermal inertia, radial heat exchange, heat loss, and numerical dispersion.

### Approximate steady-state limit

If material temperatures approach a stationary condition and the radial resistance network can be represented by the combined resistance R<sub>i</sub> + R<sub>g</sub>, a useful analytical comparison is:

$$T_{out,\infty}\approx T_{gr}+(T_{inlet}-T_{gr})\exp\left[-\frac{\theta L}{\dot{m}c_{p,w}(R_i+R_g)}\right]$$

This is a **comparison approximation**, not a guarantee of exact agreement with every discrete implementation and boundary treatment.

### Sensitivity checks

At a minimum, compare predictions for several:

- axial point counts (for example 10, 20, 40);
- time steps (for example 1.0, 0.5, 0.25 s);
- pipe lengths and mass flows;
- insulation series;
- initial temperature assumptions.

Inspect changes in the outlet temperature curve, especially the first arrival time and the front's spreading.

### Energy-balance checks

For a dynamically stored-energy analysis, check whether:

$$\Delta E_{stored}\approx E_{in}-E_{out}-E_{loss}$$

over the simulated pipe and ground control volumes, using the same inlet/outlet and ground-flux conventions as the discretisation.

Because the code uses point-based element capacities at both ends, careful endpoint accounting is necessary when evaluating total energy numerically.

### Validation status

The repository does not currently include:

- automated unit or regression tests;
- a benchmark against the original Pálsson numerical examples;
- manufacturer transient measurements;
- documented quantitative experimental validation.

The methodology can be investigated against published research on district-heating pipe thermal inertia [4–6], but those external studies do **not** independently validate the numerical results of this specific script.

## Assumptions and limitations

The current model assumes:

- one buried, pre-insulated steel pipe with fixed axial direction;
- constant water mass flow and prescribed inlet temperature;
- a common temperature for water and steel at each axial element;
- a common temperature for insulation and casing at each axial element;
- constant thermophysical material properties;
- homogeneous soil conductivity and heat capacity;
- a fixed undisturbed-ground temperature;
- no explicit axial conduction in the pipe, insulation, or ground;
- no dynamic hydraulic pressure/momentum solution;
- no flow reversal, shutoff switching, or variable-flow boundary handling;
- no explicit separate dynamic state for the neighbouring supply/return pipe;
- no groundwater advection, soil moisture migration, or weather-driven soil boundary;
- no thermal bridges, joints, valves, fittings, or pipe-support losses.

The model does not resolve turbulent mixing, cross-sectional water temperature gradients, or detailed radial temperature fields.

The numerical method also lacks automatic mesh refinement, Courant checking, and conservative endpoint-volume accounting. Parameter validity and convergence must be assessed by the user.

**For research or engineering design, numerical verification and physical validation should precede use of the results for operational decisions.**

## License

The repository includes **CC0 1.0 Universal** in [LICENSE](LICENSE), permitting broad reuse of materials covered by the dedication.

CC0 does not impose a legal attribution requirement, but citing the model's scientific origin and the Python implementation is strongly recommended for academic and engineering use.

The underlying methodology remains attributable to **Hálldór Pálsson** [1]. The historical LOGSTOR catalogue remains the original manufacturer's material [2].

## Acknowledgements

Above all, **I give thanks to Allah (C.C.), Al-‘Alīm (The All-Knowing), the source of all knowledge and wisdom**, for the understanding and opportunities that have made this work possible.

This work is dedicated to the loving memory of my mother, **Esma Tol**, and my father, **Bekir Tol**.

I acknowledge the open-source scientific and engineering community for sharing knowledge, methods, and technical tools that support reproducible research.

Special acknowledgement is due to **Hálldór Pálsson** for the methodological foundation on which the pipe element model is based.

## How to cite

**Python implementation and archived release**

Tol, H. İ. (2020). *DynamicPipeModel_Python.* Zenodo. [https://doi.org/10.5281/zenodo.4225488](https://doi.org/10.5281/zenodo.4225488).

The historical Zenodo title remains unchanged. The current GitHub repository is:

[Tol, H. İ. *Transient Thermal Modelling of Buried District Heating Pipes in Python*.](https://github.com/DrTol/dh-transient-pipe-thermal-model)

Please identify the exact GitHub commit used if the implementation contributes to a scientific study.

**Original numerical methodology**

Pálsson, H. (2000). *Methods for Planning and Operating Decentralized Combined Heat and Power Plants.* Risø-R-1185(EN), Risø National Laboratory / Technical University of Denmark, especially pp. 60–69. [DTU publication record](https://orbit.dtu.dk/en/publications/methods-for-planning-and-operating-decentralized-combined-heat-an/).

## References

1. **Pálsson, H. (2000).** *Methods for Planning and Operating Decentralized Combined Heat and Power Plants.* Risø-R-1185(EN), Risø National Laboratory, Denmark, especially pp. 60–69. [DTU Orbit](https://orbit.dtu.dk/en/publications/methods-for-planning-and-operating-decentralized-combined-heat-an/).
2. **LOGSTOR (2018).** *Product Catalogue*, version 2018.12. Historical dimensions used in <code>PipeCatalogue.py</code>. [Historical catalogue URL](https://www.logstor.com/media/6115/product-catalogue-uk-201812.pdf).
3. **IEA EBC Annex 60.** *New Generation Computational Tools for Building and Community Energy Systems*, final report, Activity 2.2, district-energy modelling approaches. [Online report](https://www.iea-annex60.org/finalReport/activity_2_2.html).
4. **Giraud and co-authors (2017).** Experimental validation of heat transport modelling in district heating networks. *Energy, 137*, 961–968. [DOI](https://doi.org/10.1016/j.energy.2017.02.161).
5. **Accounting for pipeline thermal capacity in district heating simulations (2021).** *Energy*. [Publication page](https://www.sciencedirect.com/science/article/pii/S0360544220327705).
6. **Modeling district heating pipelines using a hybrid dynamic thermal network approach (2024).** *Energy, 290*, 130107. [DOI](https://doi.org/10.1016/j.energy.2023.130107).

These additional publications provide context for transient transport and thermal-inertia modelling. They are **not claimed as sources of algorithms directly implemented in this 2020 example**.

---

**Keywords:** district heating pipe transient model, dynamic district heating pipe Python, buried pre-insulated steel pipe, pipe thermal inertia, transient heat transfer, heat transport delay, thermal propagation, water-steel-insulation-ground model, district heating temperature dynamics, soil heat loss, radial thermal resistance, explicit advection implicit heat exchange, pipe element method, Hálldór Pálsson, LOGSTOR pipe catalogue, district heating Python.
