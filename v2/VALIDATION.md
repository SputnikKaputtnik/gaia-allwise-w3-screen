# Validation on new stars

Codes in validation.csv are 1 for an alert, 0 for no alert and −1 for inconclusive. The 160 stars are distinct from the W4 development fields. Unchanged images have no verified truth labels.

| Input | Images | Legacy alerts / open | Core alerts / open | Combined alerts / open |
|---|---:|---:|---:|---:|
| Unchanged | 160 | 13 / 4 | 8 / 1 | 19 / 3 |
| 3″ | 1104 | 181 / 24 | 164 / 0 | 281 / 22 |
| 5″ | 1104 | 467 / 57 | 381 / 0 | 627 / 44 |

138 stars passed both checks on the unchanged image. Each contributed eight angles at each separation. Inconclusive is counted as no detection for this comparison.

3″ · Added detections 9.1 percentage points (95% star bootstrap 6.4 to 12.0).
5″ · Added detections 14.5 percentage points (95% star bootstrap 10.9 to 18.5).

The bootstrap describes sampling variation among the selected fields only. Synthetic equal-flux pairs with a fixed W1 position cannot establish the fraction of true contaminants. Additional alerts on unchanged fields require review.
