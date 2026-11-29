# ML-1 model comparison

Outer `StratifiedGroupKFold` by sample, stratified by superpopulation. Hyperparameters and thresholds are chosen with inner `GroupKFold` on the training samples only. Intervals are 95% bootstrap-over-samples percentiles.

constant 0.0 on every ML-0 row; not used as a feature.
NA on every ML-0 row; kept, so logistic/RF see a missing indicator and XGBoost sees NaN.
Included as extra XGBoost/RF candidates. max_depth 143 (complex) and 84 (deletion) are far above the grid {3, 6, 10} and are not defaults.

Excluded split `test`: 20 samples, 106648 rows.

## Per class

### deletion

n = 362049 (311833 positive / 50216 negative).

| Model | n | AP | AP CI | ROC AUC | Precision @ recall≥0.90 | Recall @ recall≥0.90 | Recall @ precision≥0.95 |
|:--|---:|---:|:--|---:|---:|---:|---:|
| sr>0 | 362049 | 0.949 | [0.949, 0.950] | 0.833 | 0.954 | 0.954 | 0.954 |
| logistic f1 | 362049 | 0.978 | [0.977, 0.978] | 0.909 | 0.970 | 0.900 | 0.958 |
| logistic f1+context | 362049 | 0.977 | [0.977, 0.978] | 0.909 | 0.970 | 0.900 | 0.958 |
| xgboost f1 | 362049 | 0.997 | [0.997, 0.997] | 0.984 | 0.995 | 0.898 | 0.992 |
| xgboost f1+context | 362049 | 0.998 | [0.997, 0.998] | 0.989 | 0.997 | 0.897 | 0.996 |

Auto choice: `xgboost f1+context` — highest recall_at_precision95 (0.9956).

XGBoost gain (mean over outer training fits), top 15:

`xgboost f1`: split_support_mean (185), split_support_min (143), n_bp_no_split_support (71.4), bp_uncertainty_sum (5.8), n_tokens_alt (4.72), sv_bp_uncertainty_max (4.08), is_het (3.66), len_affected_over_span (3.36), af (3.36), span (2.92), len_affected (2.91), log10_len_affected (2.84), split_support_max (2.77), rearr_pc1 (2.65), log10_span (2.62)
`xgboost f1+context`: split_support_mean (298), split_support_min (170), n_bp_no_split_support (119), af (7.28), bp_uncertainty_sum (6.68), is_het (6.37), n_tokens_alt (6.02), sv_bp_uncertainty_max (5.61), frac_segdup (4.64), len_affected_over_span (3.7), log10_len_affected (3.47), len_affected (3.43), gc_flank_500 (3.25), span (3.19), frac_simple_repeat (3.16)

### duplication

n = 59622 (46685 positive / 12937 negative).

| Model | n | AP | AP CI | ROC AUC | Precision @ recall≥0.90 | Recall @ recall≥0.90 | Recall @ precision≥0.95 |
|:--|---:|---:|:--|---:|---:|---:|---:|
| sr>0 | 59622 | 0.927 | [0.925, 0.929] | 0.855 | 0.933 | 0.958 | not reachable |
| logistic f1 | 59622 | 0.970 | [0.968, 0.972] | 0.930 | 0.964 | 0.900 | 0.947 |
| logistic f1+context | 59622 | 0.972 | [0.970, 0.973] | 0.932 | 0.964 | 0.901 | 0.946 |
| xgboost f1 | 59622 | 0.994 | [0.994, 0.995] | 0.983 | 0.992 | 0.901 | 0.984 |
| xgboost f1+context | 59622 | 0.995 | [0.994, 0.996] | 0.986 | 0.994 | 0.902 | 0.987 |

Auto choice: `xgboost f1+context` — highest recall_at_precision95 (0.9870).

XGBoost gain (mean over outer training fits), top 15:

`xgboost f1`: n_bp_no_split_support (211), split_support_min (84), n_duplicated_blocks (77.1), split_support_mean (74.2), n_novel_adjacencies (29.2), split_support_max (14.1), ref_pc1 (5.44), n_blocks_ref (4.55), rearr_pc2 (2.82), af (2.52), n_tokens_alt (2.49), is_het (2.44), next_is_ref_het (2.39), span (2.37), log10_span (2.24)
`xgboost f1+context`: n_bp_no_split_support (506), split_support_min (141), split_support_mean (139), n_duplicated_blocks (96), n_novel_adjacencies (39.7), split_support_max (32), n_blocks_ref (7.28), rearr_pc2 (4.23), frac_simple_repeat (3.87), n_tokens_alt (3.58), len_affected (3.17), af (3.02), gc_flank_500 (3), log10_len_affected (2.93), span (2.92)

### inversion

n = 816 (500 positive / 316 negative).

| Model | n | AP | AP CI | ROC AUC | Precision @ recall≥0.90 | Recall @ recall≥0.90 | Recall @ precision≥0.95 |
|:--|---:|---:|:--|---:|---:|---:|---:|
| sr>0 | 816 | 0.655 | [0.630, 0.682] | 0.583 | 0.613 | 1.000 | not reachable |
| logistic f1 | 816 | 0.982 | [0.976, 0.986] | 0.967 | 0.956 | 0.904 | 0.894 |
| logistic f1+context | 816 | 0.980 | [0.960, 0.995] | 0.983 | 0.979 | 0.920 | 0.966 |
| xgboost f1 | 816 | 0.997 | [0.995, 0.999] | 0.995 | 0.994 | 0.930 | 0.986 |
| xgboost f1+context | 816 | 0.998 | [0.996, 0.999] | 0.996 | 0.994 | 0.946 | 0.988 |

Auto choice: `xgboost f1` — xgboost f1 (0.9860) is inside the xgboost f1+context recall_at_precision95 CI [0.9775, 0.9961] and is simpler.

Beats `sr>0` on AP outside the bootstrap CI: logistic f1, logistic f1+context, xgboost f1, xgboost f1+context.
`sr>0` AP CI width is 0.052 ([0.630, 0.682]).

XGBoost gain (mean over outer training fits), top 15:

`xgboost f1`: n_bp_no_split_support (41), split_support_min (30.6), inner_block_len_max (18.3), log10_span (11.7), span (8.54), len_affected_over_span (5.97), len_affected (3.32), log10_len_affected (2.68), score_vs_ref_per_kb (2.28), split_support_mean (2.1), bp_uncertainty_mean (2.01), score_vs_ref (1.87), split_support_sum (1.87), bp_uncertainty_max (1.65), score_vs_ref_per_bp (1.6)
`xgboost f1+context`: n_bp_no_split_support (48.8), split_support_min (26.8), inner_block_len_max (16.9), log10_span (11.5), span (10.3), len_affected_over_span (8.28), len_affected (4.28), log10_len_affected (2.61), split_support_mean (2.43), split_support_sum (2.27), score_vs_ref_per_kb (2.06), bp_uncertainty_mean (1.66), gc_flank_500 (1.62), score_vs_ref (1.58), min_bp_total_support (1.4)

### complex

n = 34059 (14897 positive / 19162 negative).

| Model | n | AP | AP CI | ROC AUC | Precision @ recall≥0.90 | Recall @ recall≥0.90 | Recall @ precision≥0.95 |
|:--|---:|---:|:--|---:|---:|---:|---:|
| sr>0 | 34059 | 0.680 | [0.674, 0.686] | 0.804 | 0.437 | 1.000 | not reachable |
| logistic f1 | 34059 | 0.897 | [0.892, 0.901] | 0.914 | 0.727 | 0.900 | 0.571 |
| logistic f1+context | 34059 | 0.900 | [0.895, 0.904] | 0.915 | 0.732 | 0.900 | 0.586 |
| xgboost f1 | 34059 | 0.968 | [0.966, 0.970] | 0.966 | 0.902 | 0.904 | 0.875 |
| xgboost f1+context | 34059 | 0.971 | [0.969, 0.973] | 0.970 | 0.920 | 0.904 | 0.883 |

Auto choice: `xgboost f1+context` — highest recall_at_precision95 (0.8834).

XGBoost gain (mean over outer training fits), top 15:

`xgboost f1`: split_support_min (115), n_bp_no_split_support (79.1), n_duplicated_blocks (15.5), split_support_mean (14), num_sv (10.5), n_inverted_blocks (9.15), af (6.84), split_support_max (5.83), is_het (5.21), n_novel_adjacencies (5.18), sv_bp_uncertainty_max (4.14), n_bp_no_pair_support (3.86), n_tokens_alt (3.59), len_affected_over_span (3.43), inner_block_len_mean (3.09)
`xgboost f1+context`: n_bp_no_split_support (150), split_support_min (112), split_support_mean (20.2), n_duplicated_blocks (16.7), num_sv (10), n_inverted_blocks (8.06), af (7.78), split_support_max (6.46), is_het (6.1), n_novel_adjacencies (5.75), sv_bp_uncertainty_max (5.1), n_bp_no_pair_support (4.06), len_affected_over_span (3.67), frac_simple_repeat (3.64), frac_segdup (3.53)

## Precision at the recall ≥ 0.90 threshold, by superpopulation

### deletion

| Model | AFR | AMR | EAS | EUR | SAS |
|:--|---:|---:|---:|---:|---:|
| sr>0 | 0.955 | 0.954 | 0.951 | 0.954 | 0.954 |
| logistic f1 | 0.970 | 0.970 | 0.967 | 0.970 | 0.970 |
| logistic f1+context | 0.970 | 0.970 | 0.968 | 0.970 | 0.971 |
| xgboost f1 | 0.994 | 0.996 | 0.995 | 0.996 | 0.996 |
| xgboost f1+context | 0.996 | 0.998 | 0.996 | 0.997 | 0.997 |

### duplication

| Model | AFR | AMR | EAS | EUR | SAS |
|:--|---:|---:|---:|---:|---:|
| sr>0 | 0.931 | 0.928 | 0.933 | 0.940 | 0.935 |
| logistic f1 | 0.960 | 0.965 | 0.965 | 0.969 | 0.965 |
| logistic f1+context | 0.959 | 0.963 | 0.965 | 0.968 | 0.966 |
| xgboost f1 | 0.988 | 0.993 | 0.993 | 0.995 | 0.993 |
| xgboost f1+context | 0.992 | 0.994 | 0.995 | 0.995 | 0.996 |

### inversion

| Model | AFR | AMR | EAS | EUR | SAS |
|:--|---:|---:|---:|---:|---:|
| sr>0 | 0.612 | 0.562 | 0.586 | 0.622 | 0.687 |
| logistic f1 | 0.942 | 0.920 | 0.988 | 0.952 | 0.981 |
| logistic f1+context | 0.990 | 0.978 | 1.000 | 0.952 | 0.972 |
| xgboost f1 | 1.000 | 1.000 | 1.000 | 0.988 | 0.981 |
| xgboost f1+context | 1.000 | 1.000 | 1.000 | 0.988 | 0.982 |

### complex

| Model | AFR | AMR | EAS | EUR | SAS |
|:--|---:|---:|---:|---:|---:|
| sr>0 | 0.465 | 0.424 | 0.429 | 0.429 | 0.436 |
| logistic f1 | 0.729 | 0.717 | 0.717 | 0.730 | 0.740 |
| logistic f1+context | 0.726 | 0.726 | 0.728 | 0.734 | 0.747 |
| xgboost f1 | 0.888 | 0.903 | 0.907 | 0.901 | 0.912 |
| xgboost f1+context | 0.908 | 0.920 | 0.929 | 0.915 | 0.932 |

