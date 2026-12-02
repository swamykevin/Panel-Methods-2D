# Numerical validation

The MATLAB algebra was independently cross-checked with a NumPy translation using the same 2-D kernels, 32-point Gauss-Legendre integration and exterior self-influence limits.

## Symmetry test

Case: NACA 0012, 80 panels, `alpha = 0 deg`, `Uinf = 1`, 24 quadrature points.

| Check | CS-LVPM | Hess-Smith |
|---|---:|---:|
| Maximum no-penetration residual | `7.77e-16` | `5.68e-16` |
| Kutta residual | `0.00e+00` | `1.11e-16` |
| Upper/lower Cp symmetry error | `6.66e-16` | `8.88e-16` |
| Pressure-integrated CL | `8.87e-17` | `8.13e-18` |

The constant-vortex duality errors were `3.05e-16` in the normal matrix and `4.44e-16` in the tangential matrix.

## Representative comparison

Case: NACA 6409, 200 panels, `Uinf = 1`, 32 quadrature points.

| AoA [deg] | CS-LVPM CL | CS-LVPM CL_KJ | Hess CL | Hess CL_KJ |
|---:|---:|---:|---:|---:|
| -8 | -0.22591 | -0.22994 | -0.20800 | -0.20078 |
| 0 | 0.80620 | 0.85915 | 0.73823 | 0.75021 |
| 8 | 1.82995 | 1.93152 | 1.67213 | 1.68660 |
| 16 | 2.82904 | 2.96629 | 2.57539 | 2.59016 |

Across these four cases, the largest no-penetration residual was `5.36e-14` for CS-LVPM and `4.11e-15` for Hess-Smith. These values are numerical reference results, not experimental or viscous-CFD validation. High-incidence results are mathematical potential-flow predictions and do not model stall.

