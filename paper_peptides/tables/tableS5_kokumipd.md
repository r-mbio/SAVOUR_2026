**Table S5. Internal comparison with the KokumiPD graph network on our kokumi test split**

| Model | AUC | AP |
|---|---|---|
| SAVOUR model (kokumi) | 0.842 | 0.492 |
| KokumiPD GNN | 0.601 | 0.114 |

38 held-out kokumi positives against random protein fragments (548 rows). A different task from the one the network was trained for (kokumi against other-taste molecules), and its training set may contain some of our test positives; read it as a sanity check, not a head-to-head benchmark.
