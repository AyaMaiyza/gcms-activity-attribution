"""Figure: where each identified GC-MS constituent sits relative to its own MIC.

Sargassum aquifolium methanol extract vs Staphylococcus aureus ATCC 25923,
extract endpoint 25 mg/mL. Writes fig_attribution.png beside this script.
"""
from pathlib import Path
import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np

mpl.rcParams.update({
    "font.size": 9, "axes.labelsize": 9, "axes.titlesize": 9,
    "legend.fontsize": 7, "xtick.labelsize": 7, "ytick.labelsize": 7,
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.titlelocation": "left", "axes.titleweight": "normal",
    "xtick.direction": "out", "ytick.direction": "out",
    "legend.frameon": False, "savefig.dpi": 400, "savefig.bbox": "tight",
    "pdf.fonttype": 42, "ps.fonttype": 42,
})

ENDPOINT = 25_000.0                      # ug/mL  (= 25 mg/mL)
# name, peak-area % (siloxane removed, renormalised), own MIC ug/mL,
# MIC is a lower bound?, MIC firmly established?
CONSTITUENTS = [
    ("Palmitic acid",      11.44, 102.6, True,  True),
    ("Oleic acid",          5.34,  32.0, False, True),
    ("Phytol-type isomer", 27.75,  31.0, False, False),
]
FOCAL, MUTED, GREY = "#1f5c8b", "#b08968", "#7a7a7a"


def main() -> None:
    conc = [pct / 100 * ENDPOINT for _, pct, _, _, _ in CONSTITUENTS]
    factor = [c / mic for c, (_, _, mic, _, _) in zip(conc, CONSTITUENTS)]

    fig, ax = plt.subplots(figsize=(6.5, 3.3))
    for i, ((name, _, mic, bound, known), c, f) in enumerate(
            zip(CONSTITUENTS, conc, factor)):
        ax.plot([mic, c], [i, i], color=GREY, lw=1.2, alpha=0.8, zorder=1)
        ax.plot(mic, i, "o", ms=8, mec=MUTED, mew=1.8,
                mfc=("white" if not known else MUTED), zorder=3)
        ax.plot(c, i, "o", ms=9, color=FOCAL, zorder=3)
        ax.annotate(("≤ " if bound else "") + f"{f:.0f}×", (c, i),
                    xytext=(9, 0), textcoords="offset points", va="center",
                    color=FOCAL, fontweight="bold", fontsize=8)

    ax.set_yticks(np.arange(len(CONSTITUENTS)),
                  [n for n, *_ in CONSTITUENTS])
    ax.set_xscale("log")
    ax.set_xlim(20, 26_000)
    ax.set_ylim(-0.5, len(CONSTITUENTS) - 0.4)
    ax.set_xticks([100, 1000, 10_000], ["100", "1k", "10k"])
    ax.set_xlabel("Concentration (µg/mL, log scale)")
    ax.set_title("Each identified constituent sits above its own "
                 "inhibitory concentration")

    ax.plot([], [], "o", ms=8, mfc=MUTED, mec=MUTED,
            label="its own reported MIC")
    ax.plot([], [], "o", ms=9, color=FOCAL,
            label="present at the extract's endpoint (25 mg/mL)")
    ax.plot([], [], "o", ms=8, mfc="white", mec=MUTED, mew=1.8,
            label="MIC not firmly established")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.30), ncol=3,
              handletextpad=0.4, columnspacing=1.4)

    out = Path(__file__).with_name("fig_attribution.png")
    fig.savefig(out)
    plt.close(fig)
    print(f"wrote {out}")
    for (name, _, mic, bound, _), c, f in zip(CONSTITUENTS, conc, factor):
        print(f"  {name:<20} {c:>9,.0f} ug/mL vs MIC "
              f"{'>=' if bound else '  '}{mic:>6.1f} = {f:>6.1f}x")
    print(f"  sum of ratios (SigmaFIC) = {sum(factor):.1f}")


if __name__ == "__main__":
    main()
