"""Build the public-page data and generate the README comparison figure."""
import json
import shutil
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent
reports = ROOT / "reports"
site = ROOT / "docs"
summary = json.loads((reports / "fold_summary.json").read_text(encoding="utf-8"))
(site / "results.js").write_text(
    "window.BBBP_RESULTS = " + json.dumps(summary, indent=2) + ";\n",
    encoding="utf-8",
)
shutil.copyfile(reports / "fold_metrics.csv", site / "fold_metrics.csv")

# Create the README figure from the same result files as the public page.
first_fold = json.loads((reports / "metrics.json").read_text(encoding="utf-8"))["results"]
models = ("Logistic regression", "Random forest")
colors = {"random": "#176653", "scaffold": "#a4522b"}
fig, axes = plt.subplots(1, 2, figsize=(9, 3.1), sharex=True, sharey=True, layout="constrained")
for ax, title, averaged in zip(axes, ("First test fold", "Mean of five test folds"), (False, True)):
    for i, model in enumerate(models):
        for split, offset in (("random", -0.12), ("scaffold", 0.12)):
            if averaged:
                row = next(row for row in summary if row["model"] == model and row["split"] == split)
                metric = row["roc_auc"]
                value = metric["mean"]
                ax.hlines(i + offset, metric["min"], metric["max"], color=colors[split], alpha=0.55)
            else:
                value = next(row["roc_auc"] for row in first_fold[split]["metrics"]
                             if row["model"] == model and row["partition"] == "test")
            ax.scatter(value, i + offset, color=colors[split], s=42, zorder=3,
                       label=split.capitalize() if i == 0 else None)
    ax.set(title=title, xlabel="Test ROC-AUC", xlim=(0.79, 0.97))
    ax.set_yticks(range(len(models)), models)
    ax.grid(axis="x", color="#dce4d9")
    ax.set_axisbelow(True)
    ax.spines[["top", "right", "left"]].set_visible(False)
axes[0].invert_yaxis()
handles, labels = axes[0].get_legend_handles_labels()
fig.legend(handles, labels, loc="outside upper center", ncols=2, frameon=False)
fig.savefig(reports / "split_comparison.png", dpi=180)
plt.close(fig)
shutil.copyfile(reports / "split_comparison.png", site / "comparison.png")
