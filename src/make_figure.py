"""Generate Fig. 1 from the permanent polynomials and the analytic existence bound."""

from math import e, log, log1p
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import ScalarFormatter
import numpy as np

from finite_checks import DESIGNS, sector_factor, tagged_polynomial, ten_photon_coefficients


def guaranteed_weight(n):
    harmonic = sum(1 / k for k in range(1, n + 1))
    factors = [float(sector_factor(n - k)) for k in range(n + 1)]

    def log_lower(eps):
        term = 1.
        total = factors[0]
        for k in range(1, n + 1):
            term *= 2 * eps / ((1 - eps) * k)
            total += factors[k] * term
        return n * (log1p(-eps) + 1 - log(2)) - harmonic + log(total)

    lo, hi = 0., 1 - 2 / e
    assert log_lower(lo) > 0 and log_lower(hi) < 0
    for _ in range(44):
        mid = (hi + lo) / 2
        if log_lower(mid) > 0:
            lo = mid
        else:
            hi = mid
    return lo


def main():
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8, "pdf.fonttype": 42,
                         "axes.spines.top": False, "axes.spines.right": False})
    fig, (left, right) = plt.subplots(1, 2, figsize=(7.05, 2.75), layout="constrained")
    teal, orange, ink = "#006e71", "#ac4d16", "#293e50"
    sums_a, sums_g = ([float(y) for y in x] for x in ten_photon_coefficients())
    weights = np.linspace(0, .45, 181)
    signal = np.array([tagged_polynomial(sums_g, t) for t in weights])
    ref = np.array([tagged_polynomial(sums_a, t) for t in weights])
    left.axhline(1, color=".5", linewidth=.85, zorder=0)
    left.plot(weights * 100, signal / sums_a[-1], color=teal, label="Identical, untagged")
    left.plot(weights * 100, signal / ref, color=orange, label="Equally tagged")
    quarter_signal = tagged_polynomial(sums_g, .25)
    quarter_reference = tagged_polynomial(sums_a, .25)
    for y, color in [(quarter_signal / sums_a[-1], teal), (quarter_signal / quarter_reference, orange)]:
        left.scatter(25, y, s=20, color=color, zorder=3)
    left.set(xlim=(0, 45), ylim=(0, 1.82), xlabel="Private weight per photon (%)",
             ylabel="Bunching probability ratio")
    left.legend(loc="upper right", frameon=False, title="Ten-photon reference", title_fontsize=8)
    ns = list(range(10, 302, 2))
    right.plot(ns, [100 * guaranteed_weight(n) for n in ns], color=ink,
               label="Existence bound")
    right.scatter([2 * p + sum(q) for p, q, _, _ in DESIGNS],
                  [100 * float(x) for _, _, _, x in DESIGNS], color=orange,
                  marker="D", s=23, zorder=3, label="Explicit networks")
    right.axhline(100 * (1 - 2 / e), color=teal, linestyle="--", linewidth=1.,
                  label="Asymptotic threshold")
    right.set(xscale="log", xlim=(9.5, 320), ylim=(0, 28.3), xlabel="Photon number",
              ylabel="Certified private weight (%)")
    right.set_xticks([10, 20, 50, 100, 250])
    right.xaxis.set_major_formatter(ScalarFormatter())
    right.legend(loc="lower right", frameon=False)
    for ax, label in ((left, "(a)"), (right, "(b)")):
        ax.set_title(label, loc="left", fontweight="bold", fontsize=9, pad=3)
        ax.tick_params(labelsize=7.6)
    fig.savefig(Path(__file__).with_name("finite-size.pdf"), metadata={"CreationDate": None})
    plt.close(fig)


if __name__ == "__main__":
    main()
