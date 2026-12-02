**Table S6. ESM ablations: model size, layer, pooling, classifier head and features**

| Group | Configuration | kokumi AUC [95 % CI] | umami AUC [95 % CI] | bitter AUC [95 % CI] | sweet AUC [95 % CI] |
|---|---|---|---|---|---|
| reference | ESM-2 650M, layer chosen on validation, mean, +15 features, LR | 0.834 [0.744–0.907] | 0.771 [0.726–0.812] | 0.905 [0.878–0.929] | 0.777 [0.688–0.856] |
| A size x layer | ESM-2 8M, layer 2 | 0.839 [0.762–0.905] | 0.764 [0.719–0.809] | 0.912 [0.889–0.934] | 0.785 [0.687–0.867] |
| A size x layer | ESM-2 8M, layer 3 | 0.807 [0.715–0.884] | 0.753 [0.706–0.795] | 0.906 [0.879–0.931] | 0.780 [0.678–0.866] |
| A size x layer | ESM-2 8M, layer 4 | 0.831 [0.750–0.902] | 0.769 [0.721–0.811] | 0.914 [0.890–0.934] | 0.739 [0.631–0.835] |
| A size x layer | ESM-2 8M, layer 5 | 0.820 [0.727–0.900] | 0.755 [0.708–0.799] | 0.913 [0.888–0.934] | 0.743 [0.634–0.839] |
| A size x layer | ESM-2 8M, layer 6 | 0.824 [0.744–0.905] | 0.753 [0.708–0.798] | 0.914 [0.889–0.935] | 0.759 [0.654–0.853] |
| A size x layer | ESM-2 35M, layer 4 | 0.829 [0.744–0.902] | 0.774 [0.728–0.816] | 0.926 [0.905–0.946] | 0.774 [0.678–0.861] |
| A size x layer | ESM-2 35M, layer 6 | 0.840 [0.760–0.906] | 0.757 [0.713–0.801] | 0.915 [0.893–0.935] | 0.734 [0.631–0.834] |
| A size x layer | ESM-2 35M, layer 8 | 0.817 [0.725–0.892] | 0.760 [0.713–0.804] | 0.915 [0.891–0.936] | 0.735 [0.623–0.832] |
| A size x layer | ESM-2 35M, layer 10 | 0.833 [0.752–0.905] | 0.741 [0.692–0.785] | 0.928 [0.906–0.948] | 0.744 [0.638–0.837] |
| A size x layer | ESM-2 35M, layer 12 | 0.813 [0.732–0.882] | 0.747 [0.699–0.793] | 0.923 [0.901–0.944] | 0.750 [0.643–0.845] |
| A size x layer | ESM-2 650M, layer 8 | 0.846 [0.763–0.913] | 0.776 [0.731–0.818] | 0.910 [0.887–0.932] | 0.727 [0.634–0.819] |
| A size x layer | ESM-2 650M, layer 16 | 0.857 [0.778–0.922] | 0.771 [0.726–0.812] | 0.897 [0.870–0.920] | 0.768 [0.673–0.852] |
| A size x layer | ESM-2 650M, layer 22 | 0.855 [0.775–0.922] | 0.763 [0.715–0.804] | 0.905 [0.878–0.929] | 0.777 [0.688–0.856] |
| A size x layer | ESM-2 650M, layer 28 | 0.854 [0.769–0.921] | 0.770 [0.724–0.812] | 0.923 [0.901–0.944] | 0.757 [0.660–0.847] |
| A size x layer | ESM-2 650M, layer 33 | 0.834 [0.744–0.907] | 0.773 [0.726–0.814] | 0.927 [0.905–0.947] | 0.763 [0.664–0.852] |
| A size x layer | ESM-2 3B, layer 9 | 0.790 [0.689–0.883] | 0.779 [0.734–0.817] | 0.915 [0.891–0.936] | 0.772 [0.681–0.859] |
| A size x layer | ESM-2 3B, layer 18 | 0.818 [0.734–0.891] | 0.778 [0.732–0.819] | 0.908 [0.880–0.933] | 0.726 [0.616–0.833] |
| A size x layer | ESM-2 3B, layer 24 | 0.814 [0.736–0.882] | 0.782 [0.736–0.821] | 0.923 [0.899–0.947] | 0.729 [0.613–0.835] |
| A size x layer | ESM-2 3B, layer 30 | 0.822 [0.746–0.887] | 0.775 [0.730–0.817] | 0.924 [0.902–0.944] | 0.699 [0.586–0.802] |
| A size x layer | ESM-2 3B, layer 36 | 0.837 [0.754–0.901] | 0.787 [0.742–0.825] | 0.933 [0.912–0.952] | 0.760 [0.652–0.855] |
| B pooling | pooling: mean | 0.834 [0.744–0.907] | 0.771 [0.726–0.812] | 0.905 [0.878–0.929] | 0.777 [0.688–0.856] |
| B pooling | pooling: max | 0.830 [0.752–0.898] | 0.773 [0.727–0.813] | 0.898 [0.874–0.921] | 0.778 [0.686–0.860] |
| B pooling | pooling: mean+max | 0.838 [0.756–0.907] | 0.773 [0.728–0.814] | 0.900 [0.875–0.922] | 0.787 [0.704–0.866] |
| B pooling | pooling: bos | 0.810 [0.721–0.888] | 0.748 [0.703–0.791] | 0.874 [0.844–0.903] | 0.667 [0.565–0.766] |
| B pooling | pooling: mean, no literature features | 0.834 [0.744–0.907] | 0.771 [0.726–0.812] | 0.905 [0.877–0.929] | 0.775 [0.687–0.855] |
| C head | head: svm_rbf | 0.842 [0.760–0.913] | 0.791 [0.748–0.830] | 0.909 [0.888–0.929] | 0.765 [0.679–0.835] |
| C head | head: mlp | 0.780 [0.683–0.860] | 0.754 [0.708–0.798] | 0.873 [0.840–0.903] | 0.750 [0.659–0.829] |
| C head | head: random_forest | 0.808 [0.723–0.887] | 0.774 [0.730–0.816] | 0.896 [0.871–0.921] | 0.700 [0.610–0.784] |
| C head | head: knn | 0.766 [0.665–0.851] | 0.723 [0.674–0.771] | 0.798 [0.758–0.836] | 0.614 [0.518–0.717] |

AUC against random protein fragments on the held-out similarity-grouped test split, same rows and negatives as Table S1. Every configuration is reported; the regularisation of each head was chosen on validation average precision and nothing was chosen on the test split. The reference is ESM-2 650M at the layer chosen on validation for the SAVOUR model (kokumi 33, umami 16, bitter 22, sweet 22), mean pooling, plus the 15 literature features, logistic regression. Layers are 5 per model size, not all layers. ESM-2 150M was not run. Paired differences against the reference are in the result file.
