# BBBP benchmark: random and scaffold splits

This benchmark examines how test-set design affects blood–brain barrier penetration classification. It compares logistic regression and random forest classifiers using molecular fingerprints on 1,965 cleaned compounds, alongside a class-prior baseline.

Across five folds, both fingerprint classifiers had lower mean ROC-AUC under scaffold holdout than under random splitting. The results describe these evaluation protocols and do not by themselves establish performance on an independent dataset.

[Interactive project page](https://rajalwayswins.github.io/bbbp-scaffold-benchmark/) · [Evaluation notes](reports/evaluation.md) · [Reproduce the results](#reproduce)

![ROC-AUC comparison across the first fold and all five folds](reports/split_comparison.png)

The lines show the minimum and maximum ROC-AUC across the five test folds.

## Results across all five folds

| Model | Random mean ROC-AUC (range) | Scaffold mean ROC-AUC (range) | Random mean AP | Scaffold mean AP |
| --- | ---: | ---: | ---: | ---: |
| Class prior | 0.500 (0.500–0.500) | 0.500 (0.500–0.500) | 0.763 | 0.763 |
| Logistic regression | 0.905 (0.871–0.946) | 0.877 (0.842–0.899) | 0.964 | 0.952 |
| Random forest | 0.911 (0.888–0.942) | 0.879 (0.810–0.943) | 0.962 | 0.947 |

Each fold serves once as the test set, with the next fold used for validation and the other three for training. The scaffold protocol lowered mean ROC-AUC for both models, even though the first fold alone suggested the reverse. Random forest had the higher scaffold mean ROC-AUC, while logistic regression had the higher mean average precision. The ranges are descriptive and are not confidence intervals.

## First-fold results

| Model | Random ROC-AUC | Scaffold ROC-AUC | Random average precision | Scaffold average precision |
| --- | ---: | ---: | ---: | ---: |
| Class prior | 0.500 | 0.500 | 0.763 | 0.764 |
| Logistic regression | 0.891 | 0.899 | 0.958 | 0.960 |
| Random forest | 0.888 | 0.903 | 0.955 | 0.961 |

![Paired bar charts of test ROC-AUC and average precision](reports/test_metrics.png)

The random test set had 209 of 393 compounds whose scaffold group also appeared in training. The scaffold test set had zero of 394. Both test sets were about 76% positive, which explains the class-prior average precision. Both models scored slightly higher on these particular scaffold test folds. The two protocols hold out different compounds, so their difference cannot isolate the effect of scaffold overlap. The small score gap between the models does not establish a reliable winner.

## Data and method

1. The supplied CSV contains 2,050 records. The pipeline drops 11 invalid SMILES, collapses 54 redundant rows with matching labels, and removes all 20 rows from 10 compound groups with conflicting labels. The cleaned dataset has 1,965 structures, including 1,500 positives and 465 negatives.
2. RDKit canonical isomeric SMILES define duplicates. Bemis–Murcko scaffolds define groups, with all 95 acyclic compounds kept in a single group. The random and scaffold protocols use five stratified or approximately stratified folds respectively. Three folds train each model, one is for validation, and one is held out for testing. The pipeline checks that each compound belongs to exactly one partition per protocol, that each partition contains both classes, and that scaffold groups are disjoint under the grouped protocol.
3. Both learned models use the same 2,048-bit radius-2 Morgan fingerprints. Model settings are fixed in the script and the reported run uses no hyperparameter search. Test ROC-AUC and average precision measure ranking quality. The class-prior baseline assigns every sample the same score.

## Error analysis

On the scaffold test set, logistic regression had 287 true positives, 60 true negatives, 33 false positives, and 14 false negatives at an illustrative threshold of 0.5. It correctly identified 95% of the positives and 65% of the negatives. That gap is easy to miss when looking only at ROC-AUC. The threshold was fixed for illustration and the scores were not calibrated.

This error analysis covers the first scaffold fold at a single seed. The grouped test checks exact scaffold overlap within this dataset. Structurally related molecules can still have different scaffolds. The benchmark does not establish performance on an independently collected dataset.

## Reproduce

Install [uv](https://docs.astral.sh/uv/), download the [supplied CSV](https://deepchemdata.s3-us-west-1.amazonaws.com/datasets/BBBP.csv) as `data/bbbp.csv`, then run:

```sh
uv sync --locked --python 3.12
uv run --locked python benchmark.py --all-folds
uv run --locked python build_site.py
```

The public MoleculeNet CSV was verified byte-for-byte against the project input. The raw CSV, split membership, and per-compound predictions stay out of version control. The benchmark saves those derived records locally and records the input SHA-256 in the results. Use `--data` and `--output` to override the default paths.

- [Metrics and data audit](reports/metrics.json)
- [Scores for all five folds](reports/fold_metrics.csv)
- [Fold summary](reports/fold_summary.json)
- [Benchmark implementation](benchmark.py)

The static site lives in `docs/` and is published through GitHub Pages.

Dataset context and the scaffold-splitting protocol are described in [Wu et al., *MoleculeNet: A Benchmark for Molecular Machine Learning*](https://pmc.ncbi.nlm.nih.gov/articles/PMC5868307/).
