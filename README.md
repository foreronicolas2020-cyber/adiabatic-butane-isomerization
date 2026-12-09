# Adiabatic Butane Isomerization | Reactor Design & Optimization

Independent chemical reaction engineering portfolio project based on Fogler, *Elements of Chemical Reaction Engineering*, Example 11–3.

## Objective
Size ideal adiabatic liquid-phase PFR and CSTR reactors for reversible n-butane isomerization, quantify equilibrium constraints, and minimize ideal volume using a CSTR–PFR sequence.

## Model
Feed: 163 kmol/h, 90 mol% n-butane, 10 mol% inert i-pentane, 330 K. Constant liquid volumetric flow, equal reactant/product heat capacities, ideal concentration-based kinetics, no heat transfer or pressure drop.

- Energy balance: T = 330 + 6900 X/(141+161/9).
- Arrhenius: k = 31.1 exp[(65700/8.314)(1/360−1/T)].
- Van't Hoff: Kc = 3.03 exp[(6900/8.314)(1/T−1/333.15)].
- Net rate: r = k CA0 (1−X−X/Kc).
- PFR: dV/dX = FA0/r.
- CSTR: V = FA0 X/r.

## Verified results
| Metric | Value |
|---|---:|
| PFR at 70% | 2.488396 m³ |
| CSTR at 40% | 0.993041 m³ |
| PFR outlet temperature | 360.399 K |
| Adiabatic equilibrium conversion | 71.4279% |
| Optimal CSTR–PFR switch | 37.4070% |
| Combined volume at 70% | 2.329083 m³ |
| Ideal volume reduction | 6.40% |

The initial rise in rate makes a CSTR advantageous at low conversion; the subsequent decline favors plug flow. Near equilibrium, volume rises sharply. Optimization concerns ideal volume, not economic cost or operational safety. Liquid phase feasibility, catalyst behavior and nonideality require further industrial validation.

## Reproduce
```bash
pip install -r requirements.txt
python reactor.py
```
The script generates CSV profiles, inlet temperature sensitivity, and four plots (conversion, temperature, reaction rate and Levenspiel) under results/. It checks agreement between ODE integration and quadrature, positive net rates, and volume reduction.

## POLYMATH
- [PFR sizing](polymath/pfr.txt)
- [PFR profiles](polymath/profiles.txt)
- [CSTR sizing](polymath/cstr.txt)
- [Equilibrium](polymath/equilibrium.txt)


## Extension: Nonisothermal reactors with heat exchange

[Explore the heat-exchange and thermal-safety study](heat-exchange/README.md). Fogler Example 12–1: four reactor configurations, corrected parallel-reactor basis, exact countercurrent boundary-value solution, textbook validation, hot-spot detection, and runnable Colab/POLYMATH models.
