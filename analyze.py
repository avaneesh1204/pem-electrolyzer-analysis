"""Analyze a PEM electrolyzer tested with three platinum loadings.

Run with:  python analyze.py
"""
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

folder = Path(__file__).parent
LOADINGS = ["0.3", "0.6", "0.9"]        # mg of platinum per cm2 on the hydrogen side
COLORS = {"0.3": "#0072B2", "0.6": "#E69F00", "0.9": "#009E73"}
MARKERS = {"0.3": "o", "0.6": "s", "0.9": "^"}
AREA = 1.0                 # cm2
LAST_SECONDS = 10          # average the end of each step, once the current has settled
TAFEL_RANGE = (1.45, 1.55)   # V. Below this the current is mostly background
REVERSIBLE = 1.195         # V, for splitting liquid water at 65 C and 1 bar


def load(name):
    return np.loadtxt(folder / "data" / name, delimiter=",", skiprows=1).T


def polarization_curve(loading):
    """One voltage and one steady current density for each voltage step."""
    time, current, voltage = load(f"voltage_steps_{loading}.csv")
    steps = np.unique(voltage.round(2))
    density = []
    for step in steps:
        here = voltage.round(2) == step
        settled = here & (time > time[here].max() - LAST_SECONDS)
        density.append(current[settled].mean() / AREA)
    return steps, np.array(density)


def resistances(name):
    """Ohmic and charge transfer resistance from an impedance scan."""
    real, imaginary, _ = load(name)      # from high to low frequency
    # The curve crosses the real axis where the wiring inductance ends.
    k = np.flatnonzero((imaginary[:-1] > 0) & (imaginary[1:] <= 0))[0]
    share = imaginary[k] / (imaginary[k] - imaginary[k + 1])
    ohmic = real[k] + share * (real[k + 1] - real[k])
    return ohmic, real[-1] - ohmic       # the arc ends at the lowest frequency


def tafel_fit(voltage, density, ohmic):
    """Fit voltage (without the ohmic loss) against log10 of current density."""
    chosen = (voltage >= TAFEL_RANGE[0] - 0.001) & (voltage <= TAFEL_RANGE[1] + 0.001)
    return np.polyfit(np.log10(density[chosen]), (voltage - ohmic * density)[chosen], 1)


# 1. Impedance. It was only measured on the 0.9 mg/cm2 cell.
print("Impedance (ohm cm2)      ohmic   charge transfer")
scans = {}
for volts in ("1.5", "1.7"):
    for when in ("before", "after"):
        scans[volts, when] = resistances(f"impedance_{volts}V_{when}.csv")
        print(f"{volts} V, {when:6s} the test   {scans[volts, when][0]:.3f}   {scans[volts, when][1]:.3f}")
ohmic = scans["1.5", "before"][0]

# 2. Polarization curves and Tafel slopes.
curves = {loading: polarization_curve(loading) for loading in LOADINGS}
rows = ["pt_loading_mg_cm2,current_at_2V_A_cm2,tafel_slope_mV_dec,voltage_at_1A_cm2,"
        "kinetic_loss_V,ohmic_loss_V,other_loss_V"]
print("\nPt loading   A/cm2 at 2.0 V   Tafel slope (mV/dec)   voltage at 1 A/cm2")
fits = {}
for loading, (voltage, density) in curves.items():
    slope, intercept = fits[loading] = tafel_fit(voltage, density, ohmic)
    settled = density > 0.005
    at_one = np.interp(1, density[settled], voltage[settled])
    kinetic = intercept - REVERSIBLE     # log10(1) is 0, so this is the fit at 1 A/cm2
    other = at_one - REVERSIBLE - kinetic - ohmic
    print(f"{loading:>10s} {density[-1]:16.2f} {1000 * slope:22.0f} {at_one:20.3f}")
    rows.append(f"{loading},{density[-1]:.3f},{1000 * slope:.1f},{at_one:.3f},"
                f"{kinetic:.3f},{ohmic:.3f},{other:.3f}")
(folder / "results").mkdir(exist_ok=True)
(folder / "results" / "summary.csv").write_text("\n".join(rows) + "\n")

# A check: the Tafel slope also predicts the charge transfer resistance at 1.5 V.
voltage, density = curves["0.9"]
predicted = fits["0.9"][0] / np.log(10) / density[voltage == 1.5][0]
print(f"\nCharge transfer resistance at 1.5 V: {scans['1.5', 'before'][1]:.2f} from impedance, "
      f"{predicted:.2f} from the Tafel slope")

# 3. Figures.
plt.rcParams.update({"font.size": 11, "axes.spines.top": False, "axes.spines.right": False,
                     "legend.frameon": False, "savefig.dpi": 200})
(folder / "figures").mkdir(exist_ok=True)

fig, ax = plt.subplots(figsize=(6, 4.5), layout="constrained")
for loading, (voltage, density) in curves.items():
    ax.plot(density, voltage, marker=MARKERS[loading], ms=5, color=COLORS[loading],
            label=f"{loading} mg/cm² Pt")
ax.set(xlabel="Current density (A/cm²)", ylabel="Cell voltage (V)",
       title="Polarization curves for three platinum loadings")
ax.legend(loc="lower right")
fig.savefig(folder / "figures" / "polarization_curves.png")

fig, ax = plt.subplots(figsize=(6, 4.5), layout="constrained")
for loading, (voltage, density) in curves.items():
    corrected = voltage - ohmic * density
    ax.semilogx(density, corrected, MARKERS[loading], ms=5, color=COLORS[loading],
                label=f"{loading} mg/cm² Pt, {1000 * fits[loading][0]:.0f} mV/dec")
    line = np.logspace(-2.3, 0.4, 50)
    ax.semilogx(line, np.polyval(fits[loading], np.log10(line)), color=COLORS[loading], lw=1)
ax.set(xlabel="Current density (A/cm²)", ylabel="Voltage without ohmic loss (V)",
       title="Tafel fits from 1.45 to 1.55 V", ylim=(1.18, 1.66))
ax.legend(loc="lower right")
fig.savefig(folder / "figures" / "tafel_fits.png")

fig, axes = plt.subplots(1, 2, figsize=(9, 3.8), layout="constrained")
for ax, volts in zip(axes, ("1.5", "1.7")):
    for when, style in (("before", "o"), ("after", "x")):
        real, imaginary, _ = load(f"impedance_{volts}V_{when}.csv")
        shown = imaginary < 0.002
        ax.plot(1000 * real[shown], -1000 * imaginary[shown], style, ms=5,
                color="#0072B2" if when == "before" else "#D55E00", label=f"{when} the test")
    ax.set(xlabel="Z' (mΩ cm²)", ylabel="-Z'' (mΩ cm²)", title=f"{volts} V")
    ax.set_aspect("equal", adjustable="datalim")
axes[0].legend(loc="lower center")
fig.savefig(folder / "figures" / "impedance.png")
