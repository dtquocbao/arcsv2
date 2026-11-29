# ML2 frozen test split

Train: 140 samples (744731 rows). Test: 20 samples (106648 rows), scored once.
Threshold = recall >= 0.90 point chosen on training inner folds. Intervals: 95% bootstrap over test samples.

## deletion

Test n = 51524 (44395 positive / 7129 negative). Final model: `xgboost f1+context`.

| Model | AP | AP CI | ROC AUC | Precision @ train thr | Precision CI | Recall @ train thr |
|:--|---:|:--|---:|---:|:--|---:|
| sr>0 | 0.950 | [0.948, 0.952] | 0.834 | NA | [NA, NA] | NA |
| logistic f1+context | 0.978 | [0.976, 0.980] | 0.910 | 0.970 | [0.969, 0.971] | 0.898 |
| xgboost f1 | 0.997 | [0.997, 0.998] | 0.986 | 0.996 | [0.995, 0.996] | 0.897 |
| xgboost f1+context **(final)** | 0.998 | [0.998, 0.998] | 0.990 | 0.997 | [0.997, 0.998] | 0.900 |

Final model precision / recall by superpopulation:

| | AFR | AMR | EAS | EUR | SAS |
|:--|---:|---:|---:|---:|---:|
| precision | 0.997 | 0.998 | 0.997 | 0.996 | 0.998 |
| recall | 0.889 | 0.913 | 0.904 | 0.894 | 0.899 |

## duplication

Test n = 8645 (6867 positive / 1778 negative). Final model: `xgboost f1+context`.

| Model | AP | AP CI | ROC AUC | Precision @ train thr | Precision CI | Recall @ train thr |
|:--|---:|:--|---:|---:|:--|---:|
| sr>0 | 0.929 | [0.925, 0.934] | 0.851 | NA | [NA, NA] | NA |
| logistic f1+context | 0.972 | [0.970, 0.975] | 0.925 | 0.963 | [0.959, 0.966] | 0.893 |
| xgboost f1 | 0.996 | [0.995, 0.996] | 0.984 | 0.993 | [0.991, 0.995] | 0.898 |
| xgboost f1+context **(final)** | 0.996 | [0.995, 0.997] | 0.987 | 0.994 | [0.992, 0.996] | 0.895 |

Final model precision / recall by superpopulation:

| | AFR | AMR | EAS | EUR | SAS |
|:--|---:|---:|---:|---:|---:|
| precision | 0.993 | 0.996 | 0.993 | 0.996 | 0.993 |
| recall | 0.888 | 0.907 | 0.889 | 0.902 | 0.893 |

## inversion

Test n = 119 (77 positive / 42 negative). Final model: `logistic f1+context`.

| Model | AP | AP CI | ROC AUC | Precision @ train thr | Precision CI | Recall @ train thr |
|:--|---:|:--|---:|---:|:--|---:|
| sr>0 | 0.675 | [0.613, 0.737] | 0.558 | NA | [NA, NA] | NA |
| logistic f1+context **(final)** | 0.993 | [0.986, 0.999] | 0.987 | 0.973 | [0.933, 1.000] | 0.935 |
| xgboost f1 | 0.996 | [0.990, 1.000] | 0.992 | 0.986 | [0.959, 1.000] | 0.935 |
| xgboost f1+context | 0.997 | [0.991, 1.000] | 0.993 | 0.986 | [0.959, 1.000] | 0.935 |

Final model precision / recall by superpopulation:

| | AFR | AMR | EAS | EUR | SAS |
|:--|---:|---:|---:|---:|---:|
| precision | 1.000 | 1.000 | 1.000 | 0.941 | 0.923 |
| recall | 1.000 | 0.923 | 0.941 | 0.941 | 0.857 |

## complex

Test n = 4700 (2091 positive / 2609 negative). Final model: `xgboost f1+context`.

| Model | AP | AP CI | ROC AUC | Precision @ train thr | Precision CI | Recall @ train thr |
|:--|---:|:--|---:|---:|:--|---:|
| sr>0 | 0.684 | [0.664, 0.702] | 0.803 | NA | [NA, NA] | NA |
| logistic f1+context | 0.897 | [0.882, 0.911] | 0.916 | 0.733 | [0.714, 0.751] | 0.905 |
| xgboost f1 | 0.968 | [0.963, 0.973] | 0.966 | 0.913 | [0.898, 0.927] | 0.897 |
| xgboost f1+context **(final)** | 0.972 | [0.967, 0.976] | 0.970 | 0.932 | [0.915, 0.947] | 0.899 |

Final model precision / recall by superpopulation:

| | AFR | AMR | EAS | EUR | SAS |
|:--|---:|---:|---:|---:|---:|
| precision | 0.905 | 0.927 | 0.935 | 0.947 | 0.948 |
| recall | 0.894 | 0.883 | 0.887 | 0.911 | 0.917 |

