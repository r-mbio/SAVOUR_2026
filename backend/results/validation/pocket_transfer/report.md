# Pocket transfer and pocket finding: leave-one-out validation

Error = distance between the predicted site centre and the real ligand centroid on a structure where the answer is known. Success is <= 4 A for template transfer (docking-box scale).

| family | template-target pairs | median error (A) | within 4 A | within 6 A |
|---|---|---|---|---|
| bitter | 12 | 2.3 | 100% | 100% |
| classC_VFT | 12 | 2.0 | 92% | 92% |

Using the single best template per target (highest pocket identity), as the pipeline does: median error 1.9 A, 100% within 4 A (n = 8 targets).


Geometric finder (no template): top-1 pocket within 8 A of the true site for 23% of 13 structures; one of the top 3 for 31%.

