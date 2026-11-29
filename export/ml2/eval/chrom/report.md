# ML-1 model comparison

Outer `GroupKFold` by chromosome, balanced by row count. Hyperparameters and thresholds use inner `GroupKFold` on the training chromosomes. Intervals are 95% bootstrap-over-samples percentiles.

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
| logistic f1 | 362049 | 0.976 | [0.976, 0.977] | 0.906 | 0.969 | 0.900 | 0.957 |
| logistic f1+context | 362049 | 0.976 | [0.975, 0.977] | 0.905 | 0.969 | 0.900 | 0.957 |
| xgboost f1 | 362049 | 0.981 | [0.981, 0.982] | 0.922 | 0.974 | 0.896 | 0.966 |
| xgboost f1+context | 362049 | 0.981 | [0.980, 0.981] | 0.926 | 0.975 | 0.897 | 0.969 |

Auto choice: `xgboost f1+context` — highest recall_at_precision95 (0.9692).

XGBoost gain (mean over outer training fits), top 15:

`xgboost f1`: split_support_min (1.48e+03), split_support_mean (1.02e+03), n_bp_no_split_support (356), bp_uncertainty_sum (88.5), score_vs_next (66.9), n_tokens_alt (61.5), ref_pc1 (53.8), sv_bp_uncertainty_max (48.2), len_affected_over_span (35.9), rearr_pc1 (32.4), score_vs_ref (30.3), n_blocks_ref (29.6), bp_uncertainty_max (28.8), inner_block_len_min (27.1), bp_uncertainty_mean (26.8)
`xgboost f1+context`: split_support_mean (1.29e+03), split_support_min (1.03e+03), n_bp_no_split_support (487), bp_uncertainty_sum (34.4), n_tokens_alt (28.6), score_vs_next (28.3), sv_bp_uncertainty_max (25.2), af (24.7), is_het (20.3), split_support_max (17.9), len_affected_over_span (17.3), bp_uncertainty_max (15.6), rearr_pc1 (14.8), frac_segdup (14.7), n_blocks_ref (13.5)

### duplication

n = 59622 (46685 positive / 12937 negative).

| Model | n | AP | AP CI | ROC AUC | Precision @ recall≥0.90 | Recall @ recall≥0.90 | Recall @ precision≥0.95 |
|:--|---:|---:|:--|---:|---:|---:|---:|
| sr>0 | 59622 | 0.927 | [0.925, 0.929] | 0.855 | 0.933 | 0.958 | not reachable |
| logistic f1 | 59622 | 0.965 | [0.963, 0.967] | 0.922 | 0.961 | 0.903 | 0.943 |
| logistic f1+context | 59622 | 0.964 | [0.962, 0.966] | 0.920 | 0.961 | 0.905 | 0.944 |
| xgboost f1 | 59622 | 0.972 | [0.971, 0.974] | 0.935 | 0.962 | 0.902 | 0.942 |
| xgboost f1+context | 59622 | 0.975 | [0.973, 0.977] | 0.941 | 0.965 | 0.897 | 0.946 |

Auto choice: `xgboost f1+context` — highest recall_at_precision95 (0.9460).

XGBoost gain (mean over outer training fits), top 15:

`xgboost f1`: n_bp_no_split_support (353), split_support_min (283), split_support_mean (203), n_duplicated_blocks (120), n_novel_adjacencies (55.3), split_support_max (19.1), rearr_pc2 (13.1), n_blocks_ref (8.43), log10_span (5.6), next_is_ref_het (5.5), af (5.5), ref_pc1 (5.23), span (5.22), n_tokens_alt (5.1), len_affected_over_span (5.01)
`xgboost f1+context`: n_bp_no_split_support (678), split_support_min (366), split_support_mean (342), n_duplicated_blocks (109), n_novel_adjacencies (63.2), split_support_max (35.9), rearr_pc2 (22.5), n_blocks_ref (10.8), n_tokens_alt (9.24), frac_simple_repeat (8.47), gc_flank_500 (7.65), rearr_pc1 (7.5), split_support_sum (7.35), log10_len_affected (7.1), span (6.83)

### inversion

n = 816 (500 positive / 316 negative).

| Model | n | AP | AP CI | ROC AUC | Precision @ recall≥0.90 | Recall @ recall≥0.90 | Recall @ precision≥0.95 |
|:--|---:|---:|:--|---:|---:|---:|---:|
| sr>0 | 816 | 0.655 | [0.630, 0.682] | 0.583 | 0.599 | 0.872 | not reachable |
| logistic f1 | 816 | 0.824 | [0.799, 0.847] | 0.735 | 0.737 | 0.886 | 0.354 |
| logistic f1+context | 816 | 0.846 | [0.823, 0.869] | 0.773 | 0.744 | 0.870 | 0.390 |
| xgboost f1 | 816 | 0.675 | [0.652, 0.701] | 0.713 | 0.766 | 0.974 | not reachable |
| xgboost f1+context | 816 | 0.690 | [0.665, 0.720] | 0.718 | 0.761 | 0.878 | not reachable |

Auto choice: `logistic f1+context` — highest recall_at_precision95 (0.3900).

Beats `sr>0` on AP outside the bootstrap CI: logistic f1, logistic f1+context.
`sr>0` AP CI width is 0.052 ([0.630, 0.682]).

XGBoost gain (mean over outer training fits), top 15:

`xgboost f1`: n_bp_no_split_support (57.8), split_support_min (34.9), split_support_mean (24.4), inner_block_len_max (14.9), len_affected (11), span (8.08), len_affected_over_span (7.85), log10_len_affected (6.75), inner_block_len_mean (3.86), log10_span (3.81), num_paths (2.96), log10_num_paths (2.67), score_vs_ref (2.65), sv_bp_uncertainty_max (2.58), score_vs_ref_per_bp (2.57)
`xgboost f1+context`: n_bp_no_split_support (38.7), split_support_mean (37.3), split_support_min (32.3), inner_block_len_max (17.3), log10_len_affected (12.7), len_affected (9.78), len_affected_over_span (8.82), inner_block_len_mean (8.23), log10_span (7.59), span (6.07), log10_num_paths (4.55), score_vs_ref (3.07), inner_block_len_min (2.98), gc_flank_500 (2.84), sv_bp_uncertainty_max (2.78)

### complex

n = 34059 (14897 positive / 19162 negative).

| Model | n | AP | AP CI | ROC AUC | Precision @ recall≥0.90 | Recall @ recall≥0.90 | Recall @ precision≥0.95 |
|:--|---:|---:|:--|---:|---:|---:|---:|
| sr>0 | 34059 | 0.680 | [0.674, 0.686] | 0.804 | 0.511 | 0.947 | not reachable |
| logistic f1 | 34059 | 0.881 | [0.876, 0.886] | 0.906 | 0.709 | 0.902 | not reachable |
| logistic f1+context | 34059 | 0.884 | [0.879, 0.888] | 0.906 | 0.708 | 0.897 | not reachable |
| xgboost f1 | 34059 | 0.915 | [0.912, 0.919] | 0.924 | 0.748 | 0.900 | 0.630 |
| xgboost f1+context | 34059 | 0.917 | [0.914, 0.921] | 0.926 | 0.755 | 0.899 | 0.646 |

Auto choice: `xgboost f1+context` — highest recall_at_precision95 (0.6458).

XGBoost gain (mean over outer training fits), top 15:

`xgboost f1`: split_support_min (432), n_bp_no_split_support (227), split_support_mean (75), n_duplicated_blocks (43.4), split_support_max (28.6), num_sv (22.3), n_inverted_blocks (20.3), n_novel_adjacencies (17.8), is_het (15.6), sv_bp_uncertainty_max (15.2), af (14.9), n_tokens_alt (12.1), inner_block_len_mean (11.3), len_affected_over_span (11.1), score_vs_ref_per_kb (10.4)
`xgboost f1+context`: split_support_min (348), n_bp_no_split_support (347), split_support_mean (97.3), n_duplicated_blocks (40.1), split_support_max (25.3), sv_bp_uncertainty_max (17.7), num_sv (17.3), n_inverted_blocks (16.1), n_novel_adjacencies (14.7), af (14.3), is_het (12.9), frac_simple_repeat (11.1), n_tokens_alt (10.3), len_affected_over_span (10.1), inner_block_len_mean (9.7)

## Precision at the recall ≥ 0.90 threshold, by superpopulation

### deletion

| Model | AFR | AMR | EAS | EUR | SAS |
|:--|---:|---:|---:|---:|---:|
| sr>0 | 0.955 | 0.954 | 0.951 | 0.954 | 0.954 |
| logistic f1 | 0.970 | 0.969 | 0.967 | 0.969 | 0.970 |
| logistic f1+context | 0.970 | 0.969 | 0.967 | 0.969 | 0.970 |
| xgboost f1 | 0.974 | 0.974 | 0.972 | 0.974 | 0.974 |
| xgboost f1+context | 0.975 | 0.976 | 0.974 | 0.976 | 0.976 |

### duplication

| Model | AFR | AMR | EAS | EUR | SAS |
|:--|---:|---:|---:|---:|---:|
| sr>0 | 0.931 | 0.928 | 0.933 | 0.940 | 0.935 |
| logistic f1 | 0.957 | 0.960 | 0.960 | 0.965 | 0.962 |
| logistic f1+context | 0.957 | 0.958 | 0.962 | 0.965 | 0.962 |
| xgboost f1 | 0.962 | 0.961 | 0.963 | 0.965 | 0.961 |
| xgboost f1+context | 0.962 | 0.964 | 0.966 | 0.968 | 0.964 |

### inversion

| Model | AFR | AMR | EAS | EUR | SAS |
|:--|---:|---:|---:|---:|---:|
| sr>0 | 0.605 | 0.544 | 0.559 | 0.625 | 0.669 |
| logistic f1 | 0.727 | 0.705 | 0.729 | 0.745 | 0.780 |
| logistic f1+context | 0.756 | 0.718 | 0.713 | 0.755 | 0.774 |
| xgboost f1 | 0.757 | 0.739 | 0.759 | 0.783 | 0.793 |
| xgboost f1+context | 0.756 | 0.740 | 0.748 | 0.753 | 0.807 |

### complex

| Model | AFR | AMR | EAS | EUR | SAS |
|:--|---:|---:|---:|---:|---:|
| sr>0 | 0.537 | 0.497 | 0.501 | 0.505 | 0.512 |
| logistic f1 | 0.713 | 0.699 | 0.702 | 0.714 | 0.718 |
| logistic f1+context | 0.703 | 0.699 | 0.705 | 0.711 | 0.722 |
| xgboost f1 | 0.753 | 0.736 | 0.738 | 0.748 | 0.764 |
| xgboost f1+context | 0.758 | 0.744 | 0.750 | 0.749 | 0.773 |

