# ML2 models on 1.9.0 test calls

Models: manifest (fit_s=0.0).
1.7.5 test rows: 106648. 1.9.0 test rows: 130210.
Intervals are a 95% bootstrap over test genomes. Precision and recall use the stored training threshold. Matched insertions are within 200 bp; other classes need reciprocal overlap ≥ 0.5.

## Call counts

| Class | 1.7.5 | 1.9.0 |
|:--|---:|---:|
| deletion | 51978 | 51694 |
| duplication | 8741 | 8579 |
| inversion | 180 | 180 |
| complex | 4923 | 4876 |
| insertion | 40308 | 64228 |
| other | 518 | 653 |

## deletion

Final model `xgboost f1+context` threshold 0.948.

| | n | AP | AP CI | Precision | Recall |
|:--|---:|---:|:--|---:|---:|
| 1.9.0 | 51242 | 0.998 | [0.998, 0.998] | 0.997 | 0.899 |
| 1.7.5 | 51524 | 0.998 | [0.998, 0.998] | 0.997 | 0.900 |
| sr>0 1.9.0 | 51242 | 0.951 | [0.949, 0.953] | | |
| sr>0 1.7.5 | 51524 | 0.950 | [0.948, 0.952] | | |

Matched scored calls: 51566 (pairs 51566). Score delta p10/p50/p90 = -0.001 / 0.000 / 0.001.

## duplication

Final model `xgboost f1+context` threshold 0.946.

| | n | AP | AP CI | Precision | Recall |
|:--|---:|---:|:--|---:|---:|
| 1.9.0 | 8483 | 0.996 | [0.996, 0.997] | 0.994 | 0.897 |
| 1.7.5 | 8645 | 0.996 | [0.995, 0.997] | 0.994 | 0.895 |
| sr>0 1.9.0 | 8483 | 0.936 | [0.933, 0.940] | | |
| sr>0 1.7.5 | 8645 | 0.929 | [0.925, 0.934] | | |

Matched scored calls: 8533 (pairs 8533). Score delta p10/p50/p90 = -0.001 / 0.000 / 0.001.

## inversion

Final model `logistic f1+context` threshold 0.767.

| | n | AP | AP CI | Precision | Recall |
|:--|---:|---:|:--|---:|---:|
| 1.9.0 | 119 | 0.994 | [0.986, 0.999] | 0.973 | 0.936 |
| 1.7.5 | 119 | 0.993 | [0.986, 0.999] | 0.973 | 0.935 |
| sr>0 1.9.0 | 119 | 0.682 | [0.620, 0.747] | | |
| sr>0 1.7.5 | 119 | 0.675 | [0.613, 0.737] | | |

Matched scored calls: 179 (pairs 179). Score delta p10/p50/p90 = -0.000 / -0.000 / 0.000.

## complex

Final model `xgboost f1+context` threshold 0.318.

| | n | AP | AP CI | Precision | Recall |
|:--|---:|---:|:--|---:|---:|
| 1.9.0 | 4653 | 0.973 | [0.968, 0.977] | 0.936 | 0.900 |
| 1.7.5 | 4700 | 0.972 | [0.967, 0.976] | 0.932 | 0.899 |
| sr>0 1.9.0 | 4653 | 0.691 | [0.672, 0.709] | | |
| sr>0 1.7.5 | 4700 | 0.684 | [0.664, 0.702] | | |

Matched scored calls: 4752 (pairs 4752). Score delta p10/p50/p90 = -0.003 / 0.000 / 0.003.

