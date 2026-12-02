# ESM ablations (size, layer, pooling, head)

Same split and negatives as Table S1. AUC against random fragments on the held-out test split (95 % bootstrap interval); the difference is the reference minus the configuration (an interval that excludes zero means the configuration is worse than the reference).

## kokumi (production layer 33, test positives 38)

| Group | Configuration | Validation AUC | Test AUC [95 % CI] | Reference minus this [95 % CI] |
|---|---|---|---|---|
| reference | ESM-2 650M, production layer, mean, +15 features, LR | 0.741 | 0.834 [0.744–0.907] | — |
| A size x layer | ESM-2 8M, layer 2 | 0.744 | 0.839 [0.762–0.905] | -0.004 [-0.028, +0.021] |
| A size x layer | ESM-2 8M, layer 3 | 0.728 | 0.807 [0.715–0.884] | +0.028 [-0.005, +0.061] |
| A size x layer | ESM-2 8M, layer 4 | 0.768 | 0.831 [0.750–0.902] | +0.003 [-0.031, +0.039] |
| A size x layer | ESM-2 8M, layer 5 | 0.769 | 0.820 [0.727–0.900] | +0.016 [-0.019, +0.052] |
| A size x layer | ESM-2 8M, layer 6 | 0.749 | 0.824 [0.744–0.905] | +0.011 [-0.028, +0.054] |
| A size x layer | ESM-2 35M, layer 4 | 0.775 | 0.829 [0.744–0.902] | +0.006 [-0.025, +0.035] |
| A size x layer | ESM-2 35M, layer 6 | 0.776 | 0.840 [0.760–0.906] | -0.006 [-0.044, +0.028] |
| A size x layer | ESM-2 35M, layer 8 | 0.775 | 0.817 [0.725–0.892] | +0.017 [-0.013, +0.052] |
| A size x layer | ESM-2 35M, layer 10 | 0.764 | 0.833 [0.752–0.905] | +0.001 [-0.041, +0.038] |
| A size x layer | ESM-2 35M, layer 12 | 0.747 | 0.813 [0.732–0.882] | +0.021 [-0.002, +0.046] |
| A size x layer | ESM-2 650M, layer 8 | 0.704 | 0.846 [0.763–0.913] | -0.012 [-0.031, +0.005] |
| A size x layer | ESM-2 650M, layer 16 | 0.750 | 0.857 [0.778–0.922] | -0.022 [-0.055, +0.002] |
| A size x layer | ESM-2 650M, layer 22 | 0.762 | 0.855 [0.775–0.922] | -0.021 [-0.054, +0.007] |
| A size x layer | ESM-2 650M, layer 28 | 0.730 | 0.854 [0.769–0.921] | -0.019 [-0.043, +0.002] |
| A size x layer | ESM-2 650M, layer 33 | 0.741 | 0.834 [0.744–0.907] | +0.000 [+0.000, +0.000] |
| A size x layer | ESM-2 3B, layer 9 | 0.752 | 0.790 [0.689–0.883] | +0.045 [-0.011, +0.109] |
| A size x layer | ESM-2 3B, layer 18 | 0.746 | 0.818 [0.734–0.891] | +0.016 [-0.031, +0.066] |
| A size x layer | ESM-2 3B, layer 24 | 0.739 | 0.814 [0.736–0.882] | +0.021 [-0.030, +0.072] |
| A size x layer | ESM-2 3B, layer 30 | 0.742 | 0.822 [0.746–0.887] | +0.013 [-0.039, +0.068] |
| A size x layer | ESM-2 3B, layer 36 | 0.747 | 0.837 [0.754–0.901] | -0.003 [-0.042, +0.047] |
| B pooling | pooling: mean | 0.741 | 0.834 [0.744–0.907] | +0.000 [+0.000, +0.000] |
| B pooling | pooling: max | 0.733 | 0.830 [0.752–0.898] | +0.004 [-0.019, +0.028] |
| B pooling | pooling: mean+max | 0.742 | 0.838 [0.756–0.907] | -0.004 [-0.018, +0.010] |
| B pooling | pooling: bos | 0.757 | 0.810 [0.721–0.888] | +0.024 [-0.013, +0.062] |
| B pooling | pooling: mean, no literature features | 0.742 | 0.834 [0.744–0.907] | +0.001 [-0.001, +0.002] |
| C head | head: svm_rbf | 0.784 | 0.842 [0.760–0.913] | -0.007 [-0.042, +0.028] |
| C head | head: mlp | 0.678 | 0.780 [0.683–0.860] | +0.055 [+0.004, +0.109] |
| C head | head: random_forest | 0.801 | 0.808 [0.723–0.887] | +0.026 [-0.023, +0.079] |
| C head | head: knn | 0.580 | 0.766 [0.665–0.851] | +0.069 [+0.007, +0.137] |

## umami (production layer 16, test positives 139)

| Group | Configuration | Validation AUC | Test AUC [95 % CI] | Reference minus this [95 % CI] |
|---|---|---|---|---|
| reference | ESM-2 650M, production layer, mean, +15 features, LR | 0.763 | 0.771 [0.726–0.812] | — |
| A size x layer | ESM-2 8M, layer 2 | 0.772 | 0.764 [0.719–0.809] | +0.006 [-0.023, +0.034] |
| A size x layer | ESM-2 8M, layer 3 | 0.797 | 0.753 [0.706–0.795] | +0.018 [-0.013, +0.047] |
| A size x layer | ESM-2 8M, layer 4 | 0.754 | 0.769 [0.721–0.811] | +0.002 [-0.023, +0.029] |
| A size x layer | ESM-2 8M, layer 5 | 0.750 | 0.755 [0.708–0.799] | +0.016 [-0.011, +0.044] |
| A size x layer | ESM-2 8M, layer 6 | 0.757 | 0.753 [0.708–0.798] | +0.018 [-0.009, +0.043] |
| A size x layer | ESM-2 35M, layer 4 | 0.755 | 0.774 [0.728–0.816] | -0.004 [-0.024, +0.017] |
| A size x layer | ESM-2 35M, layer 6 | 0.768 | 0.757 [0.713–0.801] | +0.013 [-0.011, +0.035] |
| A size x layer | ESM-2 35M, layer 8 | 0.778 | 0.760 [0.713–0.804] | +0.011 [-0.014, +0.033] |
| A size x layer | ESM-2 35M, layer 10 | 0.762 | 0.741 [0.692–0.785] | +0.030 [+0.009, +0.053] |
| A size x layer | ESM-2 35M, layer 12 | 0.765 | 0.747 [0.699–0.793] | +0.024 [-0.001, +0.047] |
| A size x layer | ESM-2 650M, layer 8 | 0.760 | 0.776 [0.731–0.818] | -0.005 [-0.024, +0.013] |
| A size x layer | ESM-2 650M, layer 16 | 0.763 | 0.771 [0.726–0.812] | +0.000 [+0.000, +0.000] |
| A size x layer | ESM-2 650M, layer 22 | 0.759 | 0.763 [0.715–0.804] | +0.008 [-0.003, +0.020] |
| A size x layer | ESM-2 650M, layer 28 | 0.764 | 0.770 [0.724–0.812] | +0.001 [-0.011, +0.012] |
| A size x layer | ESM-2 650M, layer 33 | 0.767 | 0.773 [0.726–0.814] | -0.002 [-0.017, +0.014] |
| A size x layer | ESM-2 3B, layer 9 | 0.777 | 0.779 [0.734–0.817] | -0.008 [-0.038, +0.020] |
| A size x layer | ESM-2 3B, layer 18 | 0.755 | 0.778 [0.732–0.819] | -0.007 [-0.031, +0.015] |
| A size x layer | ESM-2 3B, layer 24 | 0.766 | 0.782 [0.736–0.821] | -0.011 [-0.033, +0.010] |
| A size x layer | ESM-2 3B, layer 30 | 0.777 | 0.775 [0.730–0.817] | -0.005 [-0.025, +0.015] |
| A size x layer | ESM-2 3B, layer 36 | 0.774 | 0.787 [0.742–0.825] | -0.016 [-0.038, +0.003] |
| B pooling | pooling: mean | 0.763 | 0.771 [0.726–0.812] | +0.000 [+0.000, +0.000] |
| B pooling | pooling: max | 0.762 | 0.773 [0.727–0.813] | -0.002 [-0.013, +0.009] |
| B pooling | pooling: mean+max | 0.766 | 0.773 [0.728–0.814] | -0.002 [-0.012, +0.007] |
| B pooling | pooling: bos | 0.712 | 0.748 [0.703–0.791] | +0.023 [-0.007, +0.054] |
| B pooling | pooling: mean, no literature features | 0.763 | 0.771 [0.726–0.812] | +0.000 [-0.001, +0.002] |
| C head | head: svm_rbf | 0.751 | 0.791 [0.748–0.830] | -0.020 [-0.033, -0.006] |
| C head | head: mlp | 0.762 | 0.754 [0.708–0.798] | +0.016 [-0.017, +0.051] |
| C head | head: random_forest | 0.757 | 0.774 [0.730–0.816] | -0.003 [-0.022, +0.015] |
| C head | head: knn | 0.711 | 0.723 [0.674–0.771] | +0.047 [+0.005, +0.088] |

## bitter (production layer 22, test positives 200)

| Group | Configuration | Validation AUC | Test AUC [95 % CI] | Reference minus this [95 % CI] |
|---|---|---|---|---|
| reference | ESM-2 650M, production layer, mean, +15 features, LR | 0.902 | 0.905 [0.878–0.929] | — |
| A size x layer | ESM-2 8M, layer 2 | 0.905 | 0.912 [0.889–0.934] | -0.007 [-0.026, +0.011] |
| A size x layer | ESM-2 8M, layer 3 | 0.871 | 0.906 [0.879–0.931] | -0.001 [-0.019, +0.018] |
| A size x layer | ESM-2 8M, layer 4 | 0.890 | 0.914 [0.890–0.934] | -0.008 [-0.026, +0.008] |
| A size x layer | ESM-2 8M, layer 5 | 0.903 | 0.913 [0.888–0.934] | -0.007 [-0.025, +0.010] |
| A size x layer | ESM-2 8M, layer 6 | 0.891 | 0.914 [0.889–0.935] | -0.008 [-0.028, +0.012] |
| A size x layer | ESM-2 35M, layer 4 | 0.900 | 0.926 [0.905–0.946] | -0.021 [-0.039, -0.005] |
| A size x layer | ESM-2 35M, layer 6 | 0.882 | 0.915 [0.893–0.935] | -0.010 [-0.032, +0.008] |
| A size x layer | ESM-2 35M, layer 8 | 0.893 | 0.915 [0.891–0.936] | -0.010 [-0.031, +0.009] |
| A size x layer | ESM-2 35M, layer 10 | 0.889 | 0.928 [0.906–0.948] | -0.022 [-0.046, -0.003] |
| A size x layer | ESM-2 35M, layer 12 | 0.887 | 0.923 [0.901–0.944] | -0.018 [-0.039, +0.003] |
| A size x layer | ESM-2 650M, layer 8 | 0.897 | 0.910 [0.887–0.932] | -0.005 [-0.024, +0.014] |
| A size x layer | ESM-2 650M, layer 16 | 0.888 | 0.897 [0.870–0.920] | +0.009 [-0.003, +0.022] |
| A size x layer | ESM-2 650M, layer 22 | 0.902 | 0.905 [0.878–0.929] | +0.000 [+0.000, +0.000] |
| A size x layer | ESM-2 650M, layer 28 | 0.904 | 0.923 [0.901–0.944] | -0.017 [-0.029, -0.007] |
| A size x layer | ESM-2 650M, layer 33 | 0.908 | 0.927 [0.905–0.947] | -0.021 [-0.037, -0.007] |
| A size x layer | ESM-2 3B, layer 9 | 0.901 | 0.915 [0.891–0.936] | -0.009 [-0.029, +0.009] |
| A size x layer | ESM-2 3B, layer 18 | 0.910 | 0.908 [0.880–0.933] | -0.002 [-0.022, +0.018] |
| A size x layer | ESM-2 3B, layer 24 | 0.914 | 0.923 [0.899–0.947] | -0.018 [-0.035, +0.000] |
| A size x layer | ESM-2 3B, layer 30 | 0.910 | 0.924 [0.902–0.944] | -0.019 [-0.036, -0.004] |
| A size x layer | ESM-2 3B, layer 36 | 0.893 | 0.933 [0.912–0.952] | -0.028 [-0.049, -0.010] |
| B pooling | pooling: mean | 0.902 | 0.905 [0.878–0.929] | +0.000 [+0.000, +0.000] |
| B pooling | pooling: max | 0.884 | 0.898 [0.874–0.921] | +0.007 [-0.009, +0.022] |
| B pooling | pooling: mean+max | 0.890 | 0.900 [0.875–0.922] | +0.006 [-0.003, +0.016] |
| B pooling | pooling: bos | 0.887 | 0.874 [0.844–0.903] | +0.031 [+0.013, +0.049] |
| B pooling | pooling: mean, no literature features | 0.901 | 0.905 [0.877–0.929] | +0.001 [-0.000, +0.002] |
| C head | head: svm_rbf | 0.893 | 0.909 [0.888–0.929] | -0.004 [-0.021, +0.012] |
| C head | head: mlp | 0.878 | 0.873 [0.840–0.903] | +0.033 [+0.014, +0.053] |
| C head | head: random_forest | 0.893 | 0.896 [0.871–0.921] | +0.009 [-0.011, +0.029] |
| C head | head: knn | 0.828 | 0.798 [0.758–0.836] | +0.108 [+0.077, +0.143] |

## sweet (production layer 22, test positives 30)

| Group | Configuration | Validation AUC | Test AUC [95 % CI] | Reference minus this [95 % CI] |
|---|---|---|---|---|
| reference | ESM-2 650M, production layer, mean, +15 features, LR | 0.765 | 0.777 [0.688–0.856] | — |
| A size x layer | ESM-2 8M, layer 2 | 0.824 | 0.785 [0.687–0.867] | -0.008 [-0.039, +0.022] |
| A size x layer | ESM-2 8M, layer 3 | 0.801 | 0.780 [0.678–0.866] | -0.003 [-0.049, +0.044] |
| A size x layer | ESM-2 8M, layer 4 | 0.809 | 0.739 [0.631–0.835] | +0.036 [-0.010, +0.086] |
| A size x layer | ESM-2 8M, layer 5 | 0.784 | 0.743 [0.634–0.839] | +0.034 [-0.012, +0.080] |
| A size x layer | ESM-2 8M, layer 6 | 0.739 | 0.759 [0.654–0.853] | +0.018 [-0.037, +0.068] |
| A size x layer | ESM-2 35M, layer 4 | 0.811 | 0.774 [0.678–0.861] | +0.002 [-0.033, +0.038] |
| A size x layer | ESM-2 35M, layer 6 | 0.807 | 0.734 [0.631–0.834] | +0.041 [-0.009, +0.093] |
| A size x layer | ESM-2 35M, layer 8 | 0.797 | 0.735 [0.623–0.832] | +0.041 [-0.010, +0.094] |
| A size x layer | ESM-2 35M, layer 10 | 0.796 | 0.744 [0.638–0.837] | +0.032 [-0.014, +0.080] |
| A size x layer | ESM-2 35M, layer 12 | 0.784 | 0.750 [0.643–0.845] | +0.027 [-0.023, +0.075] |
| A size x layer | ESM-2 650M, layer 8 | 0.676 | 0.727 [0.634–0.819] | +0.051 [-0.034, +0.142] |
| A size x layer | ESM-2 650M, layer 16 | 0.780 | 0.768 [0.673–0.852] | +0.009 [-0.018, +0.040] |
| A size x layer | ESM-2 650M, layer 22 | 0.765 | 0.777 [0.688–0.856] | +0.000 [+0.000, +0.000] |
| A size x layer | ESM-2 650M, layer 28 | 0.763 | 0.757 [0.660–0.847] | +0.020 [-0.009, +0.053] |
| A size x layer | ESM-2 650M, layer 33 | 0.741 | 0.763 [0.664–0.852] | +0.014 [-0.030, +0.061] |
| A size x layer | ESM-2 3B, layer 9 | 0.834 | 0.772 [0.681–0.859] | +0.002 [-0.063, +0.065] |
| A size x layer | ESM-2 3B, layer 18 | 0.799 | 0.726 [0.616–0.833] | +0.050 [-0.036, +0.138] |
| A size x layer | ESM-2 3B, layer 24 | 0.806 | 0.729 [0.613–0.835] | +0.047 [-0.031, +0.128] |
| A size x layer | ESM-2 3B, layer 30 | 0.763 | 0.699 [0.586–0.802] | +0.077 [-0.005, +0.160] |
| A size x layer | ESM-2 3B, layer 36 | 0.804 | 0.760 [0.652–0.855] | +0.017 [-0.048, +0.080] |
| B pooling | pooling: mean | 0.765 | 0.777 [0.688–0.856] | +0.000 [+0.000, +0.000] |
| B pooling | pooling: max | 0.800 | 0.778 [0.686–0.860] | -0.001 [-0.040, +0.037] |
| B pooling | pooling: mean+max | 0.782 | 0.787 [0.704–0.866] | -0.010 [-0.036, +0.015] |
| B pooling | pooling: bos | 0.758 | 0.667 [0.565–0.766] | +0.110 [+0.011, +0.205] |
| B pooling | pooling: mean, no literature features | 0.765 | 0.775 [0.687–0.855] | +0.001 [-0.001, +0.003] |
| C head | head: svm_rbf | 0.735 | 0.765 [0.679–0.835] | +0.013 [-0.033, +0.062] |
| C head | head: mlp | 0.666 | 0.750 [0.659–0.829] | +0.028 [-0.040, +0.091] |
| C head | head: random_forest | 0.760 | 0.700 [0.610–0.784] | +0.076 [+0.018, +0.136] |
| C head | head: knn | 0.721 | 0.614 [0.518–0.717] | +0.163 [+0.069, +0.257] |
