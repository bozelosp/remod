"""Draw the historical, endpoint and passive-cable comparisons from their saved measurements."""

import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
BLUE = "#226581"
ORANGE = "#ad461f"


def read(name):
    return json.loads((HERE / name).read_text())


def draw():
    with plt.rc_context({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False,
                         "axes.titlelocation": "left", "axes.titleweight": "bold"}):
        fig, (radial, growth, electrical) = plt.subplots(1, 3, figsize=(12.2, 4), layout="constrained")
        table = next(t for t in read("history.json")["radial"]
                     if t["study"] == "ca3" and t["table"] == "average_sholl_basal_length.txt")
        cells = table["rows"]["control"]
        for key, label, color in (("single", "Mean across cells", BLUE), ("plot", "Archived plotting table", ORANGE)):
            radial.plot([r["upper_um"] for r in cells], [r[key][0] for r in cells], ".-", color=color, label=label)
        marks = read("paper-markers.json")["panels"][0]["control_marks"]
        mark = next(m for m in marks if m["table"] == table["table"])
        radial.plot(mark["shell_upper_um"], mark["estimated_printed_value"], "o", ms=8, mfc="none",
                    mec="black", label="Published marker (Fig. 6A)")
        radial.set(title="CA3 control basal dendrites", xlabel="Outer shell radius (µm)", ylabel="Length in shell (µm)", ylim=(0, 1700))
        radial.legend(loc="upper right", frameon=False, fontsize=8)

        means = read("transfer.json")["all"]["cell_means"]
        for metric, label, color in (("energy_um", "Ensemble energy score", BLUE),
                                     ("mean_distance_um", "Mean error of one draw", ORANGE)):
            vals = [means[m][metric] for m in ("fixed", "pooled")]
            growth.plot([0, 1], vals, "o-", color=color, label=label)
            for x, val in enumerate(vals):
                growth.annotate(f"{val:.2f}", (x, val), xytext=(0, 7), textcoords="offset points", ha="center", color=color)
        growth.set(title="Endpoint forecasts in 24 cells", ylabel="Distance (µm), lower is better",
                   xticks=[0, 1], xticklabels=["Fixed 5°", "Pooled angles"], xlim=(-.28, 1.28), ylim=(0, 10))
        growth.legend(loc="lower center", frameon=False, fontsize=8)

        electrical.axhline(0, color=".55", lw=1, ls=":")
        labels = {"original": "Original five cells", "additional": "Four additional cells"}
        seen = set()
        for cell in read("electrical.json")["cells"]:
            if "arms" not in cell:
                continue
            contrasts = []
            for basis in ("length_only", "length_and_area"):
                arms = cell["arms"][basis]
                pruning, uniform = [arms[arm]["sites"]["100"]["mesh"]["input_dc_mohm"]
                                    for arm in ("terminal_pruning", "uniform_shortening")]
                contrasts.append(pruning - uniform)
            cohort = cell["cohort"]
            electrical.plot([0, 1], contrasts, "o-" if cohort == "original" else "s--", lw=1.1, ms=4,
                            color=BLUE if cohort == "original" else ORANGE,
                            label=labels[cohort] if cohort not in seen else None)
            seen.add(cohort)
        electrical.set(title="Somatic input resistance", ylabel="Pruning minus shortening (MΩ)", xlim=(-.24, 1.24),
                       xticks=[0, 1], xticklabels=["Length matched", "Length and area\nmatched"])
        electrical.legend(loc="upper left", frameon=False, fontsize=8)
        for ax in (radial, growth, electrical):
            ax.grid(axis="y", color=".90", lw=.7)
            ax.set_axisbelow(True)
        fig.savefig(HERE / "comparison.png", dpi=160)
        plt.close(fig)


if __name__ == "__main__":
    draw()
