# Nonisothermal Butane Isomerization: Heat Exchange and Thermal Safety

Extension of Fogler Example 11–3 based on Example 12–1 and supplied textbook POLYMATH reports. Ten parallel 5 m³ reactors, each receiving 14.67 kmol/h n-butane and, for finite coolant cases, 500 kg/h coolant. Ideal liquid-phase model; 325 K maximum temperature.

[Open notebook in Colab](https://colab.research.google.com/github/foreronicolas2020-cyber/adiabatic-butane-isomerization/blob/main/heat-exchange/Fogler_12_1_Colab.ipynb)

## Results (per reactor)
| Configuration | Conversion (%) | Outlet T (K) | Maximum T (K) |
|---|---:|---:|---:|
| Co-current | 71.860 | 336.710 | 372.610 |
| Countercurrent | 76.202 | 318.384 | 387.212 |
| Constant ambient | 76.320 | 317.474 | 372.024 |
| Adiabatic | 36.516 | 384.233 | 384.233 |

All four exceed 325 K internally. Outlet temperature alone cannot establish feasibility. Countercurrent BVP is initialized on the textbook branch; uniqueness and stability are not established. The textbook's adiabatic temperature of 348.2335 K is inconsistent with its conversion and energy balance; 384.2335 K is the consistent value. The book's countercurrent shooting guess 340.3 K yields approximately 314.9774 K at the coolant inlet; the BVP enforces 315 K.

## Reproduce
Run the notebook or install requirements and run reactor_heat_exchange.py. Generates profiles, plots, summary and checks textbook endpoints, boundary conditions and energy balances. The published notebook is a clean runnable version of the previously executed model, without embedded outputs. POLYMATH input files have not been run directly in POLYMATH. Summary CSV is from the executed notebook.

## Limitations
Constant ambient assumes an ideal temperature reservoir. This is a theoretical study, not a safety certification or a completed constrained optimization. Actual pressure, phase behavior, equipment ratings and controls require separate assessment.

## Reference
H. Scott Fogler, Elements of Chemical Reaction Engineering, Example 12–1, tables E12-1.1 through E12-1.4.
