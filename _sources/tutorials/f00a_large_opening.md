# Airflow through large openings

For **large openings in ventilation airflow networks**, such as open doors, large windows, corridors, and transfer openings, estimating the flow coefficient $K_{i,j}$ requires a different approach from estimating it for small cracks or leakage paths ([Allard & Utsumi, 1992](https://www.aivc.org/sites/default/files/airbase_5719.pdf)).

![wind_angle](../figures/f00_large_opening.jpeg)
> Figure 1. Pressure distribution on a large opening

The important distinction is that a large opening can support
**simultaneous airflow in opposite directions**. This occurs
particularly when indoor and outdoor air have different temperatures
(stack effect).

Consequently, a single power-law relationship,

$$
\dot V_{i,j} = K_{i,j}(P_i - P_j)^n,
$$

may not adequately describe the airflow through a large vertical
opening.

The recommended starting point is the orifice equation.

## Starting point: the orifice equation

For an opening with a uniform pressure difference, the volumetric
airflow rate is conventionally calculated as

$$
\dot V = C_d A \sqrt{\frac{2|\Delta P|}{\rho}}
$$

where:

- $C_d$ is the discharge coefficient (dimensionless);
- $A$ - opening area, m²;
- $\rho$ - air density, kg/m³;
- $\Delta P$ - pressure difference across the opening, Pa.

Comparing this equation with the power-law relationship gives

$$
\dot V = K |\Delta P|^{0.5}
$$

and therefore

$$
K = C_d A \sqrt{\frac{2}{\rho}}
$$

with units $\mathrm{m^3\,s^{-1}\,Pa^{-0.5}}$.

For a conventional sharp-edged opening, a discharge coefficient around 0.60 ... 0.65 is often used as an initial estimate. However, the actual value depends on the opening geometry and flow conditions.

**This expression is appropriate when the pressure difference is
approximately uniform over the opening.**

## Large vertical openings: pressure varies with height

Consider a vertical rectangular opening of width $W$ and height $H$, connecting two zones at different temperatures.

The static pressure difference varies with height:

$$
\Delta P(z) = P_i(z) - P_j(z).
$$

For approximately constant air densities,

$$
\frac{dP}{dz} = -\rho g.
$$

Consequently,

$$
\frac{d\Delta P}{dz} = g(\rho_j - \rho_i).
$$

There is generally a height $z_N$, called the **neutral pressure plane**, where

$$
\Delta P(z_N) = 0.
$$

Above and below this plane, the pressure difference has opposite signs. Therefore, air flows in opposite directions through different parts of the opening.

### Integration of the airflow

Consider a horizontal strip of the opening with height $dz$. Its area is

$$
dA = W \, dz.
$$

The differential airflow is

$$
d\dot V = C_d W \, dz \sqrt{\frac{2|\Delta P(z)|}{\rho}}.
$$

The total airflow in each direction is obtained by integration:

$$
\dot V_{i \rightarrow j} = C_d W \int_{\Delta P(z) > 0} \sqrt{\frac{2\Delta P(z)}{\rho_i}} \, dz
$$

and

$$
\dot V_{j \rightarrow i} = C_d W \int_{\Delta P(z) < 0} \sqrt{\frac{2|\Delta P(z)|}{\rho_j}} \, dz.
$$

These equations provide the physical description of buoyancy-driven exchange through a large vertical opening.

## Practical implementation in an airflow network

Divide the opening into horizontal strips. This is particularly suitable for a pressure-network model based on incidence matrices and nonlinear branch-flow equations.

Divide the opening into $N$ horizontal strips, each having height

$$
\Delta z = \frac{H}{N}.
$$

The area of each strip is

$$
A_k = W \Delta z.
$$

For each strip, calculate the pressure difference at its midpoint:

$$
\Delta P_k = P_i(z_k) - P_j(z_k).
$$

The flow through each strip is

$$
\dot V_k = C_d W \Delta z \sqrt{\frac{2}{\rho_k}} \operatorname{sign}(\Delta P_k) |\Delta P_k|^{1/2}.
$$

Thus, each strip is a conventional airflow-network branch with

$$
K_k = C_d W \Delta z \sqrt{\frac{2}{\rho_k}}, \qquad n = 0.5.
$$

The total signed flow is

$$
\dot V_{i,j} = \sum_{k=1}^{N} \dot V_k.
$$

This approach has several advantages:

- it accounts for the variation of hydrostatic pressure with height;
- it naturally captures the neutral pressure plane;
- it allows simultaneous airflow in opposite directions,
- it can be incorporated into an existing nonlinear airflow-network
  solver.

The method of representing large openings as multiple small openings is also described in the [CONTAM (2020)](https://nvlpubs.nist.gov/nistpubs/TechnicalNotes/NIST.TN.1887r1.pdf)  documentation.

## What values should be used for $C_d$ and $n$?

For an initial engineering estimate:

| Parameter | Recommended value |
| :--- | :--- |
| Flow exponent, $n$ | 0.5 |
| Discharge coefficient, $C_d$ | 0.60–0.65 |
| Air density, $\rho$ | Approximately 1.2 kg/m³ |
| Opening area, $A$ | Actual free opening area |

For open doors in pressurised stairwells, ASHRAE mentions a lower discharge coefficient, around 0.35, because of flow disturbances and stationary vortices. The appropriate value depends on the geometry and flow conditions.

The value $n=0.65$, often used for typical leakage paths, is not generally appropriate for a large opening governed by the orifice equation. A value of $n=0.5$ follows directly from the square-root dependence of orifice flow on pressure difference.

## Numerical example: an open door

Consider a door with:

- width: $W=0.9$ m
- height: $H=2.1$ m
- discharge coefficient: $C_d=0.65$
- air density: $\rho=1.2$ kg/m³.

The opening area is

$$
A = W H = 1.89 \, \mathrm{m^2}.
$$

Assuming a uniform pressure difference, the flow coefficient is

$$
K = 0.65 \times 1.89 \sqrt{\frac{2}{1.2}}.
$$

Therefore,

$$
K = 1.59\ \mathrm{m^3\,s^{-1}\,Pa^{-0.5}.
}
$$

This coefficient can be used in

$$
\dot V_{i,j} = 1.59 \operatorname{sign}(\Delta P) |\Delta P|^{0.5}.
$$

However, this is a unidirectional-flow approximation. It does not represent the two-way exchange caused by buoyancy.

## Recommendation for airflow-network model

For a nonlinear airflow-network formulation, the following modelling choices are appropriate:

| Opening type | Model | Exponent |
| :--- | :--- | :--- |
| Small cracks | Power law | 0.65 |
| Small ventilation openings | Orifice equation | 0.5 |
| Large horizontal openings | Orifice equation | 0.5 |
| Large vertical openings (doors, windows) | Multiple horizontal strips | 0.5 |

Large vertical openings can be implemented as multiple parallel branches, each with its own elevation and pressure difference.

This is mathematically consistent with a network formulation based on

$$
A^T\dot m + f = 0,
$$

where $A$ is the incidence matrix and $f$ is the mass flow source vector.

It also avoids introducing a special nonlinear equation for the entire opening into a fixed-point or non-linear least squares solver.

**Important:** mass flow uses the upstream density:

$$
\dot m_k = \rho_{\mathrm{up},k} \dot V_k.
$$

The upstream density can differ between strips because their flow directions can differ.

The strip approach is particularly useful because it retains the same mathematical structure for cracks, windows and doors, while accounting for the specific physics of large openings.

## Limitations

The airflow netowrk model lacks wind effect algorithms for large openings, causing systematic underestimation of external opening flow under wind conditions ([Fürbringer, Roulet, Borchiellini, 1996](https://infoscience.epfl.ch/server/api/core/bitstreams/0a142d67-3e6b-495a-a573-23613a27ac0d/content#11#21#11)). 

Concerning turbulence and inertia effects, network models fail to account for turbulence-induced additional flow and inertial forces in single-sided ventilation ([Dascalaki et al., 1999](https://doi.org/10.1016/S0378-7788(98)00050-4).

There is substantial uncertainty in discharge coefficient values: $C_d$ values for large openings vary widely (0.25  –0.75), lacking general determination methods ([Feustel, Raynor-Hoosen, 1990](https://www.aivc.org/sites/default/files/members_area/medias/pdf/Technotes/TN29%20FUNDAMENTALS%20OF%20COMIS.PDF?utm_source=chatgpt.com#page=59)). 

Regarding spatial resolution, these models assume perfect mixing within zones and cannot provide velocity distribution near openings, requiring coupling with CFD for detailed flow field prediction ([Ndione, Yoshino & Mochida, 2008](https://doi.org/10.3130/jaabe.7.125)).

## References

1. [CONTAM (2020)](https://nvlpubs.nist.gov/nistpubs/TechnicalNotes/NIST.TN.1887r1.pdf) User Manual — Multizone Airflow and Contaminant Transport Analysis, National Institute of Standards and Technology (NIST).
2. [Allard, F., & Utsumi, Y. (1992)](https://www.aivc.org/sites/default/files/airbase_5719.pdf) Airflow through large openings. Energy and buildings, 18(2), 133-145.
3. [Walton, G. N. (1989)](https://www.aivc.org/sites/default/files/airbase_3537.pdf) Airflow network models for element-based building airflow modeling.
4. [Feustel, H. E., & Raynor-Hoosen, A. (1990)](https://www.aivc.org/sites/default/files/members_area/medias/pdf/Technotes/TN29%20FUNDAMENTALS%20OF%20COMIS.PDF?utm_source=chatgpt.com#page=59). Fundamentals of the multizone air flow model-COMIS. Technical Note 29, AIVC .
5. [Energyplus (2015)](https://bigladdersoftware.com/epx/docs/8-3/engineering-reference/airflownetwork-model.html) AirflowNetwork Model. Engineering Reference.
6. [Fürbringer, J.M., Roulet, C.A., Borchiellini, R. (1996)](https://infoscience.epfl.ch/server/api/core/bitstreams/0a142d67-3e6b-495a-a573-23613a27ac0d/content#11#21#11). Annex 23 Multizone air flow modelling. Final reposrt. Evaluation of COMIS. Appendices. IEA-ECB.
7. [Dascalaki, E., Santamouris, M., Bruant, M., Balaras, C. A., Bossaer, A., Ducarme, D., & Wouters, P. (1999)](https://doi.org/10.1016/S0378-7788(98)00050-4). Modeling large openings with COMIS. Energy and Buildings, 30(1), 105-115.
8. [Ndione, J., Yoshino, H., & Mochida, A. (2008)](https://doi.org/10.3130/jaabe.7.125). New method of coupling multizone and CFD for building simulation. Journal of Asian Architecture and Building Engineering, 7(1), 125-129.
