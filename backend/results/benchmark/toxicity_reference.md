# Toxicity: our model vs the published ToxinPred 3.0 recipe on ToxinPred 3.0's data

{'train_pos': 4414, 'train_neg': 4414, 'test_pos': 1104, 'test_neg': 1104, 'test_after_neardup_filter': 1373, 'test_length_min': 4, 'test_length_max': 35}

Published (independent set): extra-trees AAC+DPC AUC 0.95, ACC 0.89, MCC 0.78; hybrid with motifs AUC 0.98, MCC 0.81.

| Test set | Model | n | AUC | AP | MCC | F1 |
|---|---|---|---|---|---|---|
| full independent test set, overall | reimplemented_extra_trees_aac_dpc | 2208 | 0.9547 | 0.9592 | 0.7944 | 0.8942 |
| full independent test set, len_4_8 | reimplemented_extra_trees_aac_dpc | 69 | 0.9061 | 0.9481 | 0.6632 | 0.8267 |
| full independent test set, len_9_15 | reimplemented_extra_trees_aac_dpc | 492 | 0.9427 | 0.9474 | 0.7503 | 0.875 |
| full independent test set, len_16_35 | reimplemented_extra_trees_aac_dpc | 1647 | 0.9601 | 0.9647 | 0.8143 | 0.9033 |
| full independent test set, overall | our_production_model | 2208 | 0.9397 | 0.9448 | 0.7544 | 0.874 |
| full independent test set, len_4_8 | our_production_model | 69 | 0.8569 | 0.9173 | 0.5429 | 0.7246 |
| full independent test set, len_9_15 | our_production_model | 492 | 0.927 | 0.9416 | 0.7335 | 0.8675 |
| full independent test set, len_16_35 | our_production_model | 1647 | 0.9465 | 0.9479 | 0.7728 | 0.8825 |
| near-duplicates removed, overall | reimplemented_extra_trees_aac_dpc | 1373 | 0.9219 | 0.905 | 0.7194 | 0.8161 |
| near-duplicates removed, len_4_8 | reimplemented_extra_trees_aac_dpc | 48 | 0.8906 | 0.9066 | 0.6187 | 0.75 |
| near-duplicates removed, len_9_15 | reimplemented_extra_trees_aac_dpc | 337 | 0.9155 | 0.9081 | 0.6698 | 0.7871 |
| near-duplicates removed, len_16_35 | reimplemented_extra_trees_aac_dpc | 988 | 0.925 | 0.9025 | 0.7435 | 0.8306 |
| near-duplicates removed, overall | our_production_model | 1373 | 0.9136 | 0.8941 | 0.7117 | 0.8135 |
| near-duplicates removed, len_4_8 | our_production_model | 48 | 0.7969 | 0.8376 | 0.55 | 0.6842 |
| near-duplicates removed, len_9_15 | our_production_model | 337 | 0.9049 | 0.8938 | 0.6947 | 0.8078 |
| near-duplicates removed, len_16_35 | our_production_model | 988 | 0.9213 | 0.8982 | 0.7286 | 0.8227 |