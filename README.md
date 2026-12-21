# 1D Heat Conduction in MATLAB

Implement numerical methods and comparative analysis of three finite-difference approaches for the 1D heat equation with Dirichlet boundary conditions ($u(0,t) = u(L,t) = 0$):

## Implemented Methods
* **FTCS (Forward-Time Central-Space):** Uses an explicit scheme, which is the fastest per step but only stable when $r = \frac{\alpha \Delta t}{\Delta x^2} \le 0.5$.
* **Backward Euler:** Implicit scheme using sparse tridiagonal matrices (`spdiags`) to optimize efficiency, stable for every change of ${\Delta t}$. (p = 1.00)
* **Crank-Nicolson:** Implicit scheme, stable for every change of ${\Delta t}$ with second-order time accuracy ( p = 2.25)

## Project Structure
```text
Heat-1d/
├── main.m                  # Create figures and compare methods (time and error)
├── src/                    # Contains functions of each method and 2 figures for Crank-Nicolson method (2D and 3D)
│   ├── solve_ftcs.m
│   ├── solve_backward_euler.m
│   ├── solve_crank_nicolson.m
│   ├── exact_solution.m
│   └── plot_heat.m
├── tests/                  # Automated unit tests 
│   └── test_methods.m
└── figures/                # Figures for README
```
## How To Run

1. Open MATLAB.
2. Run `main` to see the runtime and error diagrams.
3. Run unit tests:
```matlab
addpath('src');
runtests('tests');
```

## Results

### Temperature Evolution (Crank-Nicolson)
| 2D Heatmap | 3D Surface |
| :---: | :---: |
| ![2D Heatmap](figures/2Dheatmap_cn.png) | ![3D Surface](figures/3Dheatmap_cn.png) |

### Accuracy & Runtime Benchmarks
| Maximum Error | Execution Time |
| :---: | :---: |
| ![Maximum Error](figures/temporal_convergence.png) | ![Execution Time](figures/runtime_comparison.png) |

## Limitations

## Limitations

1. The problem is constrained to 1D.
2. Uses Dirichlet boundary conditions (both ends of the rod are fixed at $0^\circ\text{C}$), so other boundary conditions are not covered.
3. Restricted to a smooth initial condition ($u(x,0) = \sin(\pi x / L)$), so non-smooth cases (such as step functions) may not true.