# Constant-Source/Linear-Vortex and Hess-Smith Panel Methods

This MATLAB package compares two steady, incompressible, inviscid 2-D airfoil panel methods on the same NACA geometry, panel distribution, angle-of-attack sweep and influence kernels:

1. **CS-LVPM:** constant-strength source panels plus a continuous linearly varying nodal vortex sheet.
2. **Hess-Smith:** constant-strength source panels plus one global constant vortex-sheet strength.

The implementation is derived from the supplied `VortexPanelMethod.m` and `SourceVortexPanelMethod.m` scripts, but separates geometry, influence assembly, solution and plotting into reusable functions.

## Run

Open MATLAB in the repository root and run:

```matlab
ComparePanelMethods
```

To run only the new constant-source/linear-vortex method:

```matlab
ConstantSourceLinearVortexPanelMethod
```

Change the case at the top of `ComparePanelMethods.m`:

```matlab
cfg.nacaCode = '6409';
cfg.nPanels  = 200;
cfg.aoaDeg   = -8:1:16;
cfg.Uinf     = 1.0;
```

Run the numerical checks with:

```matlab
cd tests
runValidation
```

MATLAB R2020a or newer is recommended because the plotting routine uses `tiledlayout` and `exportgraphics`.

## Formulation

### Constant source + linear vortex

Panel `j` has one constant source strength,

```text
sigma_j(s) = sigma_j,
```

and a vortex strength interpolated between its endpoint nodes,

```text
gamma_j(s) = (1-s/S_j) gamma_j + (s/S_j) gamma_{j+1}.
```

There are `N` source values and `N+1` nodal vortex values. Treating all `2N+1` values as independent in only `N` impermeability equations plus one Kutta equation would be underdetermined. This package uses a well-posed particular/homogeneous decomposition:

```text
A_sigma sigma = -V_inf,n                    N equations
A_gamma gamma = 0                           N equations
K_gamma gamma = -K(V_inf + V_sigma)         1 equation
```

The source solution supplies the non-circulatory thickness flow. The linear vortex solution is a zero-normal circulation correction whose amplitude and distribution satisfy the total-flow trailing-edge Kutta condition.

### Hess-Smith

Hess-Smith solves `N` constant source strengths and one global constant vortex strength in one `(N+1) x (N+1)` system:

```text
[A_sigma  A_gamma_global] [sigma] = [-V_inf,n]
[K_sigma  K_gamma_global] [gamma]   [-K(V_inf)]
```

## Scaling convention

Positive vortex strength denotes clockwise circulation. Every influence matrix includes the physical `1/(2*pi)` factor. Consequently,

```matlab
Gamma_CSLV = sum(0.5*(gamma(1:end-1)+gamma(2:end)).*panelLength);
Gamma_Hess = gammaGlobal*sum(panelLength);
CL_KJ      = 2*Gamma/(Uinf*chord);
```

No manual `2*pi` correction is applied during post-processing. The package also checks constant-vortex source/vortex duality during influence assembly.

## Repository structure

```text
ConstantSourceLinearVortexPanel/
|-- ComparePanelMethods.m
|-- ConstantSourceLinearVortexPanelMethod.m
|-- README.md
|-- VALIDATION.md
|-- src/
|   |-- naca4Geometry.m
|   |-- buildInfluenceMatrices.m
|   |-- solveConstantSourceLinearVortex.m
|   |-- solveHessSmith.m
|   |-- postprocessPanelSolution.m
|   `-- plotPanelMethodComparison.m
`-- tests/
    `-- runValidation.m
```

When enabled, the comparison driver writes CSV, MAT and PNG results into `results/`.

## What is compared

- Surface pressure coefficient
- Pressure-integrated lift, drag and quarter-chord moment
- Kutta-Joukowski lift
- Constant-source distributions
- Linear nodal versus global constant vortex distributions
- Source-flux, no-penetration and Kutta residuals
- Raw and row-scaled matrix condition numbers

The two methods need not give identical results. Hess-Smith restricts the bound vortex sheet to one global strength and allows the source solution to adjust simultaneously. CS-LVPM resolves a nonuniform linear vortex circulation mode after computing a source particular solution.

## Limitations

- Steady, incompressible, inviscid and irrotational flow
- Attached-flow interpretation only; the code cannot predict stall
- No viscous skin-friction drag
- Pressure drag should converge toward zero; its finite value is a discretization diagnostic
- No time-dependent wake or Kelvin circulation update
- Closed trailing-edge NACA four-digit airfoils only in the included geometry generator

For a morph-pitch-heave hydrofoil, the next extension is to replace the stationary normal boundary condition with relative body velocity, add wake-induced velocity, shed a trailing-edge vortex each time step and enforce Kelvin circulation conservation.
