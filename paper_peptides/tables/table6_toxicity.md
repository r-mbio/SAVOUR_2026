**Table 6. Toxicity model against the published ToxinPred 3.0 method, on its data**

| Test set | Model | Length slice | n | AUC | AP | MCC | F1 |
|---|---|---|---|---|---|---|---|
| full independent test set | reimplemented extra trees aac dpc | overall | 2208 | 0.955 | 0.959 | 0.794 | 0.894 |
| full independent test set | reimplemented extra trees aac dpc | len_4_8 | 69 | 0.906 | 0.948 | 0.663 | 0.827 |
| full independent test set | reimplemented extra trees aac dpc | len_9_15 | 492 | 0.943 | 0.947 | 0.750 | 0.875 |
| full independent test set | reimplemented extra trees aac dpc | len_16_35 | 1647 | 0.960 | 0.965 | 0.814 | 0.903 |
| full independent test set | SAVOUR toxicity model | overall | 2208 | 0.940 | 0.945 | 0.754 | 0.874 |
| full independent test set | SAVOUR toxicity model | len_4_8 | 69 | 0.857 | 0.917 | 0.543 | 0.725 |
| full independent test set | SAVOUR toxicity model | len_9_15 | 492 | 0.927 | 0.942 | 0.734 | 0.868 |
| full independent test set | SAVOUR toxicity model | len_16_35 | 1647 | 0.947 | 0.948 | 0.773 | 0.882 |
| near-duplicates removed | reimplemented extra trees aac dpc | overall | 1373 | 0.922 | 0.905 | 0.719 | 0.816 |
| near-duplicates removed | reimplemented extra trees aac dpc | len_4_8 | 48 | 0.891 | 0.907 | 0.619 | 0.750 |
| near-duplicates removed | reimplemented extra trees aac dpc | len_9_15 | 337 | 0.915 | 0.908 | 0.670 | 0.787 |
| near-duplicates removed | reimplemented extra trees aac dpc | len_16_35 | 988 | 0.925 | 0.902 | 0.744 | 0.831 |
| near-duplicates removed | SAVOUR toxicity model | overall | 1373 | 0.914 | 0.894 | 0.712 | 0.814 |
| near-duplicates removed | SAVOUR toxicity model | len_4_8 | 48 | 0.797 | 0.838 | 0.550 | 0.684 |
| near-duplicates removed | SAVOUR toxicity model | len_9_15 | 337 | 0.905 | 0.894 | 0.695 | 0.808 |
| near-duplicates removed | SAVOUR toxicity model | len_16_35 | 988 | 0.921 | 0.898 | 0.729 | 0.823 |

Published (independent set): extra-trees AAC+DPC AUC 0.95, ACC 0.89, MCC 0.78; hybrid with motifs AUC 0.98, MCC 0.81. The re-implementation is the published method rebuilt from the plain data files (no third-party code or model was run).
