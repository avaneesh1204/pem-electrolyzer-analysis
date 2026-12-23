# PEM electrolyzer analysis

This project separates the voltage losses in a small PEM water electrolyzer and checks whether more platinum on the hydrogen side improves it. My lab group built and tested the cells in a graduate electrochemistry lab at the University of Oregon. The analysis is in Python.

## Results

| Platinum loading (mg/cm²) | Current density at 2.0 V (A/cm²) | Tafel slope (mV/decade) | Voltage at 1 A/cm² (V) |
|---|---|---|---|
| 0.3 | 2.32 | 42 | 1.731 |
| 0.6 | 2.32 | 42 | 1.727 |
| 0.9 | 2.17 | 45 | 1.744 |

![Polarization curves for three platinum loadings](figures/polarization_curves.png)

- 0.3 and 0.6 mg/cm² performed the same, so the extra platinum gave no benefit. 0.9 was slightly worse at high current.
- The Tafel slopes are close together. This makes sense because oxygen evolution on the iridium oxide side is the slow reaction, and that side was the same type in every cell.
- At 1 A/cm² about 0.35 V is lost to reaction kinetics and 0.19 V to ohmic resistance.

![Tafel fits](figures/tafel_fits.png)

The ohmic resistance is 0.19 ohm cm² from impedance, and it changed by about 1% over the test. Impedance also gives a charge transfer resistance of 0.28 ohm cm² at 1.5 V. The Tafel slope predicts the same value, so two separate measurements agree.

![Impedance before and after the test](figures/impedance.png)

## Run it

You need Python 3.9 or newer.

```
pip install -r requirements.txt
python analyze.py
```

The figures go to `figures` and the table goes to `results/summary.csv`.

## How it works

- The voltage was stepped from 1.2 to 2.0 V, with 20 seconds at each step. Each point is the average of the last 10 seconds.
- The ohmic resistance is where the impedance curve crosses the real axis.
- The Tafel slope is fitted from 1.45 to 1.55 V after removing the ohmic loss. Below 1.45 V the current barely changes with voltage, which means it is mostly background and would give a false slope.
- Kinetic loss is measured from 1.195 V, the reversible voltage at 65 °C, which was the water temperature.

## Limits

- There was one cell for each loading, so small differences could come from how each cell was built.
- Impedance was only measured on the 0.9 mg/cm² cell. I used its ohmic resistance for all three.
- The Tafel fit uses three points per cell.
