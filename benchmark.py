"""Evaluate fixed BBBP classifiers on random and scaffold splits."""
import argparse
import csv
import hashlib
import json
from collections import Counter, defaultdict
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from rdkit import Chem, rdBase
from rdkit.Chem import rdFingerprintGenerator
from rdkit.Chem.Scaffolds import MurckoScaffold
from sklearn.dummy import DummyClassifier
from sklearn.ensemble import RandomForestClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score, roc_auc_score
from sklearn.model_selection import StratifiedGroupKFold, StratifiedKFold

SEED = 42
SPLIT_NAMES = ("train", "validation", "test")


def load_data(path):
    compounds = defaultdict(list)
    audit = Counter()
    with path.open(newline="", encoding="utf-8-sig") as source:
        for row in csv.DictReader(source):
            audit["raw_rows"] += 1
            label = row["p_np"].strip()
            if label not in {"0", "1"}:
                audit["invalid_label_rows"] += 1
                continue
            smiles = row["smiles"].strip()
            with rdBase.BlockLogs():
                mol = Chem.MolFromSmiles(smiles) if smiles else None
            if mol is None or not mol.GetNumAtoms():
                audit["invalid_smiles_rows"] += 1
                continue
            canonical = Chem.MolToSmiles(mol)
            compounds[canonical].append((row["num"], row["name"], int(label)))

    clean = []
    for smiles, records in sorted(compounds.items()):
        if len({label for _, _, label in records}) > 1:
            audit["conflicting_compounds"] += 1
            audit["conflicting_rows_removed"] += len(records)
            continue
        audit["same_label_duplicates_removed"] += len(records) - 1
        row_id, name, label = records[0]
        mol = Chem.MolFromSmiles(smiles)
        scaffold = MurckoScaffold.MurckoScaffoldSmiles(mol=mol) or "<acyclic>"
        clean.append((row_id, name, label, smiles, scaffold, mol))

    labels = Counter(row[2] for row in clean)
    audit.update({"clean_rows": len(clean), "negative": labels[0], "positive": labels[1]})
    audit["invalid_label_rows"] += 0
    audit["invalid_smiles_rows"] += 0
    audit["conflicting_compounds"] += 0
    audit["conflicting_rows_removed"] += 0
    audit["unique_scaffolds"] = len({row[4] for row in clean})
    audit["acyclic_compounds"] = sum(row[4] == "<acyclic>" for row in clean)
    return clean, dict(audit)


def make_split(features, labels, scaffolds, grouped, test_fold=0):
    if grouped:
        splitter = StratifiedGroupKFold(n_splits=5, shuffle=True, random_state=SEED)
        folds = [held_out for _, held_out in splitter.split(features, labels, scaffolds)]
    else:
        splitter = StratifiedKFold(n_splits=5, shuffle=True, random_state=SEED)
        folds = [held_out for _, held_out in splitter.split(features, labels)]

    validation_fold = (test_fold + 1) % len(folds)
    train = [idx for fold, idx in enumerate(folds) if fold not in {test_fold, validation_fold}]
    partitions = dict(zip(
        SPLIT_NAMES, (np.sort(np.concatenate(train)), folds[validation_fold], folds[test_fold])
    ))
    if sorted(np.concatenate(list(partitions.values())).tolist()) != list(range(len(labels))):
        raise ValueError("Split must assign each compound exactly once.")
    if any(len(set(labels[idx])) != 2 for idx in partitions.values()):
        raise ValueError("Every partition must contain both classes.")
    if grouped:
        scaffold_sets = [set(scaffolds[idx]) for idx in partitions.values()]
        if any(left & right for i, left in enumerate(scaffold_sets) for right in scaffold_sets[i + 1:]):
            raise ValueError("Scaffold overlap between partitions.")
    return partitions


def evaluate(features, labels, partitions):
    models = {
        "Class prior": DummyClassifier(strategy="prior"),
        "Logistic regression": LogisticRegression(max_iter=2000, random_state=SEED),
        "Random forest": RandomForestClassifier(n_estimators=300, random_state=SEED, n_jobs=1),
    }
    train = partitions["train"]
    metrics, predictions = [], {}
    for name, model in models.items():
        model.fit(features[train], labels[train])
        for stage in ("validation", "test"):
            idx = partitions[stage]
            scores = model.predict_proba(features[idx])[:, 1]
            metrics.append({
                "model": name, "partition": stage,
                "roc_auc": float(roc_auc_score(labels[idx], scores)),
                "average_precision": float(average_precision_score(labels[idx], scores)),
            })
            if stage == "test":
                predictions[name] = scores
    return metrics, predictions


def plot_results(results, path):
    fig, axes = plt.subplots(1, 2, figsize=(9, 3.8), layout="constrained")
    for ax, metric, title in zip(
        axes, ("roc_auc", "average_precision"), ("ROC-AUC", "Average precision")
    ):
        for i, (name, color) in enumerate((("random", "#3376a8"), ("scaffold", "#c06930"))):
            rows = [row for row in results[name]["metrics"] if row["partition"] == "test"]
            ax.bar(np.arange(len(rows)) + (i - 0.5) * 0.32,
                   [row[metric] for row in rows], width=0.32, label=name.capitalize(),
                   color=color)
        ax.set_xticks(range(3), ["Class prior", "Logistic\nregression", "Random\nforest"])
        ax.set(ylim=(0, 1), title=title)
        ax.grid(axis="y", alpha=0.2)
        ax.set_axisbelow(True)
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="outside upper center", ncols=2, frameon=False)
    fig.savefig(path, dpi=160)
    plt.close(fig)


def run(source, output, all_folds=False):
    compounds, audit = load_data(source)
    audit["source_sha256"] = hashlib.sha256(source.read_bytes()).hexdigest()
    labels = np.asarray([row[2] for row in compounds])
    scaffolds = np.asarray([row[4] for row in compounds])
    generator = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
    features = np.stack([generator.GetFingerprintAsNumPy(row[5]) for row in compounds])
    output.mkdir(parents=True, exist_ok=True)
    results = {}
    with (output / "splits.csv").open("w", newline="", encoding="utf-8") as split_file, (
        output / "test_predictions.csv"
    ).open("w", newline="", encoding="utf-8") as predictions_file:
        splits = csv.writer(split_file)
        predictions = csv.writer(predictions_file)
        splits.writerow(["split", "partition", "id", "label", "scaffold"])
        predictions.writerow(["split", "model", "id", "label", "positive_score"])
        for scheme in ("random", "scaffold"):
            partitions = make_split(features, labels, scaffolds, grouped=scheme == "scaffold")
            metrics, scores = evaluate(features, labels, partitions)
            test = partitions["test"]
            train = partitions["train"]
            seen = set(scaffolds[train])
            results[scheme] = {
                "partitions": {
                    name: {"count": len(idx), "positive": int(labels[idx].sum())}
                    for name, idx in partitions.items()
                },
                "test_compounds_with_training_scaffold": sum(
                    bool(scaffold in seen) for scaffold in scaffolds[test]
                ),
                "metrics": metrics,
            }
            for name, idx in partitions.items():
                splits.writerows(
                    (scheme, name, compounds[i][0], labels[i], scaffolds[i]) for i in idx
                )
            for name, values in scores.items():
                predictions.writerows(
                    (scheme, name, compounds[i][0], labels[i], float(score))
                    for i, score in zip(test, values)
                )
    summary = {"seed": SEED, "audit": audit, "results": results}
    (output / "metrics.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    plot_results(results, output / "test_metrics.png")
    if all_folds:
        fold_results = []
        for scheme in ("random", "scaffold"):
            for fold in range(5):
                partitions = make_split(features, labels, scaffolds, scheme == "scaffold", fold)
                metrics, _ = evaluate(features, labels, partitions)
                for row in metrics:
                    if row["partition"] == "test":
                        fold_results.append({"split": scheme, "fold": fold + 1, **row})
        with (output / "fold_metrics.csv").open("w", newline="", encoding="utf-8") as target:
            writer = csv.DictWriter(target, fieldnames=fold_results[0].keys(), lineterminator="\n")
            writer.writeheader()
            writer.writerows(fold_results)
        summary = []
        for scheme in ("random", "scaffold"):
            for model in dict.fromkeys(row["model"] for row in fold_results):
                rows = [row for row in fold_results if row["model"] == model and row["split"] == scheme]
                entry = {"split": scheme, "model": model}
                for metric in ("roc_auc", "average_precision"):
                    values = [row[metric] for row in rows]
                    entry[metric] = {
                        "mean": float(np.mean(values)),
                        "min": min(values),
                        "max": max(values),
                    }
                summary.append(entry)
        (output / "fold_summary.json").write_text(
            json.dumps(summary, indent=2) + "\n", encoding="utf-8"
        )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=Path("data/bbbp.csv"))
    parser.add_argument("--output", type=Path, default=Path("reports"))
    parser.add_argument("--all-folds", action="store_true", help="Evaluate all five test folds.")
    args = parser.parse_args()
    run(args.data, args.output, args.all_folds)
