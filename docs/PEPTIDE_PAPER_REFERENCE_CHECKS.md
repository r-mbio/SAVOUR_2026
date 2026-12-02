# Reference checks

Every reference in the manuscript and the supplement comes from `paper_peptides/references/refs.json`. That registry holds only records that were looked up in Crossref (by DOI, or by title, first author and year) or on the arXiv abstract page (`verify_refs.py`, `build_refs.py`, 2026-11-23 to 2026-11-25). `build_manuscript.py` stops on any citation that is not in the registry, so a reference cannot be typed into the paper by hand. A reference that could not be verified was left out.

Limits of the check: the lookup confirms that the paper exists with this title, first author, year, journal and DOI. It does not confirm that the cited statement is made in it. Statements were checked against abstracts or the text where it could be read; paywalled papers were not read in full. The year shown is the year in the registry (often the online year), which can differ by one from the volume year.

Citations proposed in the co-author draft that were not used because they were wrong or could not be verified: Durrant and McCammon 2011, Wang et al. 2004 and Friesner et al. 2004 (cited for Vina, Vinardo and AutoDock4, which are Trott et al., Quiroga and Villarreal, and Morris et al.), Gupta et al. 2024 (ToxinPred 3.0 is Rathore et al. 2024), Panda et al. 2012 (the digest data are from Ibrahem et al.), McNutt et al. 2023 (not found; GNINA 1.0 is McNutt et al. 2021), Vovk et al. 2005 (record found without authors, not used).

## Manuscript (74 references)

| key | identifier | record (title) |
|---|---|---|
| abramson2024 | doi:10.1038/s41586-024-07487-w | Crossref record; Accurate structure prediction of biomolecular interactions with AlphaFold 3 |
| ahmad2020 | doi:10.3389/fphar.2020.587664 | Crossref record; G Protein-Coupled Receptors in Taste Physiology and Pharmacology |
| ahmad2023 | doi:10.1016/j.idairyj.2022.105568 | Crossref record; Investigation of free amino acids in lactic acid bacteria fermented milk and the |
| angelopoulos2023 | doi:10.1561/9781638281597 | Crossref record; Conformal Prediction: A Gentle Introduction |
| bernett2024 | doi:10.1038/s41592-024-02362-y | Crossref record; Guiding questions to avoid data leakage in biological machine learning applicati |
| brier1950 | doi:10.1175/1520-0493(1950)078<0001:vofeit>2.0.co;2 | Crossref record; VERIFICATION OF FORECASTS EXPRESSED IN TERMS OF PROBABILITY |
| charoenkwan2020umami | doi:10.1021/acs.jcim.0c00707 | Crossref record; iUmami-SCM: A Novel Sequence-Based Predictor for Prediction and Analysis of Umam |
| charoenkwan2020bitter | doi:10.1016/j.ygeno.2020.03.019 | Crossref record; iBitter-SCM: Identification and characterization of bitter peptides using a scor |
| umpred2021 | doi:10.3390/ijms222313124 | Crossref record; UMPred-FRL: A New Approach for Accurate Prediction of Umami Peptides Using Featu |
| ibitterfuse | doi:10.3390/ijms22168958 | Crossref record; iBitter-Fuse: A Novel Sequence-Based Bitter Peptide Predictor by Fusing Multi-Vi |
| charoenkwan2021bert | doi:10.1093/bioinformatics/btab133 | Crossref record; BERT4Bitter: a bidirectional encoder representations from transformers (BERT)-ba |
| saltymeta | arXiv:2609.16809 | arXiv record; SaltyMeta: a curated benchmark and protein language model-informed web tool for  |
| clemente2000 | doi:10.1016/s0924-2244(01)00007-3 | Crossref record; Enzymatic protein hydrolysates in human nutrition |
| dunkel2007 | doi:10.1021/jf071276u | Crossref record; Molecular and Sensory Characterization of γ-Glutamyl Peptides as Key Contributor |
| eberhardt2021 | doi:10.1021/acs.jcim.1c00203 | Crossref record; AutoDock Vina 1.2.0: New Docking Methods, Expanded Force Field, and Python Bindi |
| francoeur2020 | doi:10.1021/acs.jcim.0c00411 | Crossref record; Three-Dimensional Convolutional Neural Networks and a Cross-Docked Data Set for  |
| gao2021 | doi:10.1038/s41586-021-03691-0 | Crossref record; Asymmetric activation of the calcium-sensing receptor homodimer |
| geng2016 | doi:10.7554/elife.13662 | Crossref record; Structural mechanism of ligand activation in human calcium-sensing receptor |
| guo2017 | arXiv:1706.04599 | arXiv record; On Calibration of Modern Neural Networks |
| he2024kokumi | doi:10.1021/acs.jcim.3c01728 | Crossref record; Building a Kokumi Database and Machine Learning-Based Prediction: A Systematic C |
| ibrahem2024 | doi:10.3389/fmolb.2024.1444457 | Crossref record; Anticarcinogenic cationic peptides derived from tryptic hydrolysis of β-lactoglo |
| ito2013 | doi:10.1271/bbb.130151 | Crossref record; Identification of the Glutaminase Genes of Aspergillus sojae Involved in Glutama |
| jiang2022 | doi:10.3390/foods11223742 | Crossref record; IUP-BERT: Identification of Umami Peptides Based on BERT Features |
| jiang2023 | doi:10.3390/foods12071498 | Crossref record; A Machine Learning Method to Identify Umami Peptide Sequences by Using Multiplic |
| juen2025 | doi:10.1016/j.cell.2025.04.021 | Crossref record; The structure of human sweetness |
| jumper2021 | doi:10.1038/s41586-021-03819-2 | Crossref record; Highly accurate protein structure prediction with AlphaFold |
| kapoor2023 | doi:10.1016/j.patter.2023.100804 | Crossref record; Leakage and the reproducibility crisis in machine-learning-based science |
| kimlichan2006 | doi:10.1021/jf062422j | Crossref record; Quantitative Structure−Activity Relationship Study of Bitter Peptides |
| kim2022 | doi:10.1016/j.fochx.2022.100218 | Crossref record; Generation and identification of kokumi compounds and their validation by taste- |
| kim2024 | doi:10.1038/s41586-024-07253-y | Crossref record; Bitter taste receptor activation by cholesterol and an intracellular tastant |
| kim2026 | doi:10.1093/ijfood/vvag112 | Crossref record; Protecting kokumi activity of meat hydrolysates: effects of Maillard reaction on |
| lacroix2012 | doi:10.1016/j.jff.2012.01.008 | Crossref record; Evaluation of the potential of dietary proteins as precursors of dipeptidyl pept |
| lei2018 | doi:10.1080/01621459.2017.1307116 | Crossref record; Distribution-Free Predictive Inference for Regression |
| li2002 | doi:10.1073/pnas.072090199 | Crossref record; Human receptors for sweet and umami taste |
| kokumirev2020 | doi:10.1080/10408398.2020.1837726 | Crossref record; Current progress in kokumi-active peptides, evaluation and preparation methods:  |
| lin2023 | doi:10.1126/science.ade2574 | Crossref record; Evolutionary-scale prediction of atomic-level protein structure with a language  |
| liu2024bitter | doi:10.3390/ijms25189844 | Crossref record; Research on Bitter Peptides in the Field of Bioinformatics: A Comprehensive Revi |
| lv2025 | doi:10.1016/j.jmb.2025.169005 | Crossref record; iBitter-GRE: A Novel Stacked Bitter Peptide Predictor with ESM-2 and Multi-View  |
| maehashi2008 | doi:10.1016/j.bbrc.2007.11.070 | Crossref record; Bitter peptides activate hTAS2Rs, the human bitter receptors |
| maes2025 | doi:10.1016/j.jfca.2025.107386 | Crossref record; Peptide profiling to predict bitterness in fermented milk from different bacteri |
| maruyama2012 | doi:10.1371/journal.pone.0034489 | Crossref record; Kokumi Substances, Enhancers of Basic Tastes, Induce Responses in Calcium-Sensin |
| mcnutt2021 | doi:10.1186/s13321-021-00522-2 | Crossref record; GNINA 1.0: molecular docking with deep learning |
| mei2025 | doi:10.3390/foods14234057 | Crossref record; Identification of Novel Umami Peptides from Yak Bone Collagen and Mechanism Expl |
| meyerhof2010 | doi:10.1093/chemse/bjp092 | Crossref record; The Molecular Receptive Ranges of Human TAS2R Bitter Taste Receptors |
| minkiewicz2019 | doi:10.3390/ijms20235978 | Crossref record; BIOPEP-UWM Database of Bioactive Peptides: Current Opportunities |
| morris2009 | doi:10.1002/jcc.21256 | Crossref record; AutoDock4 and AutoDockTools4: Automated docking with selective receptor flexibil |
| ney1979 | doi:10.1021/bk-1979-0115.ch006 | Crossref record; Bitterness of Peptides: Amino Acid Composition and Chain Length |
| nguyen2025 | doi:10.1186/s13321-025-01078-1 | Crossref record; xBitterT5: an explainable transformer-based framework with multimodal inputs for |
| niculescu2005 | doi:10.1145/1102351.1102430 | Crossref record; Predicting good probabilities with supervised learning |
| nuemket2017 | doi:10.1038/ncomms15530 | Crossref record; Structural basis for perception of diverse chemical substances by T1r taste rece |
| ohsu2010 | doi:10.1074/jbc.m109.029165 | Crossref record; Involvement of the Calcium-sensing Receptor in Human Taste Perception |
| umamigen | doi:10.1038/s41598-022-25935-3 | Crossref record; Toward a general and interpretable umami taste predictor using a multi-objective |
| pantsar2018 | doi:10.3390/molecules23081899 | Crossref record; Binding Affinity via Docking: Fact and Fiction |
| passaro2025 | doi:10.1101/2025.06.14.659707 | Crossref record; Boltz-2: Towards Accurate and Efficient Binding Affinity Prediction |
| qi2022 | doi:10.1111/1541-4337.12916 | Crossref record; Research progress in the screening and evaluation of umami peptides |
| quiroga2016 | doi:10.1371/journal.pone.0155183 | Crossref record; Vinardo: A Scoring Function Based on Autodock Vina Improves Scoring, Docking, an |
| rathore2024 | doi:10.1016/j.compbiomed.2024.108926 | Crossref record; ToxinPred 3.0: An improved method for predicting the toxicity of peptides |
| rawlings2018 | doi:10.1093/nar/gkx1134 | Crossref record; The MEROPS database of proteolytic enzymes, their substrates and inhibitors in 2 |
| saha2001 | doi:10.1016/s0734-9750(01)00070-2 | Crossref record; Debittering of protein hydrolyzates |
| sakai2025a | doi:10.1016/j.crfs.2025.101022 | Crossref record; Umami and saltiness enhancements of textured pea proteins by combining protease- |
| sakai2025b | doi:10.3136/fstr.fstr-d-24-00222 | Crossref record; Glutamic acid production methods by protease and protein-glutaminase for plant-b |
| shen2025 | doi:10.1016/j.fochx.2025.102544 | Crossref record; In silico analysis of soybean-derived umami peptides: Discovery and interaction  |
| shi2025 | doi:10.1038/s41586-025-09302-6 | Crossref record; Structural and functional characterization of human sweet taste receptor |
| song2012 | doi:10.1371/journal.pone.0050300 | Crossref record; PROSPER: An Integrated Feature-Based Tool for Predicting Protease Substrate Clea |
| tavano2013 | doi:10.1016/j.molcatb.2013.01.011 | Crossref record; Protein hydrolysis using proteases: An important tool for food biotechnology |
| uniprot2023 | doi:10.1093/nar/gkac1052 | Crossref record; UniProt: the Universal Protein Knowledgebase in 2023 |
| trott2010 | doi:10.1002/jcc.21334 | Crossref record; AutoDock Vina: Improving the speed and accuracy of docking with a new scoring fu |
| varadi2022 | doi:10.1093/nar/gkab1061 | Crossref record; AlphaFold Protein Structure Database: massively expanding the structural coverag |
| walsh2021 | doi:10.1038/s41592-021-01205-4 | Crossref record; DOME: recommendations for supervised machine learning validation in biology |
| xia2022 | doi:10.1016/j.lwt.2022.113228 | Crossref record; Comparative study of various methods used for bitterness reduction from pea (Pis |
| tastepepai | doi:10.1371/journal.pcbi.1013602 | Crossref record; TastepepAI: An artificial intelligence platform for taste peptide de novo design |
| zhang2008 | doi:10.1073/pnas.0810174106 | Crossref record; Molecular mechanism for the umami taste synergism |
| zhang2017umami | doi:10.1111/1750-3841.13576 | Crossref record; Novel Umami Ingredients: Umami Peptides and Their Taste |
| pepbenchmark | arXiv:2604.10531 | arXiv record; PepBenchmark: A Standardized Benchmark for Peptide Machine Learning |

## Supplement (11 references)

| key | identifier | record (title) |
|---|---|---|
| charoenkwan2020umami | doi:10.1021/acs.jcim.0c00707 | Crossref record; iUmami-SCM: A Novel Sequence-Based Predictor for Prediction and Analysis of Umam |
| charoenkwan2020bitter | doi:10.1016/j.ygeno.2020.03.019 | Crossref record; iBitter-SCM: Identification and characterization of bitter peptides using a scor |
| charoenkwan2021bert | doi:10.1093/bioinformatics/btab133 | Crossref record; BERT4Bitter: a bidirectional encoder representations from transformers (BERT)-ba |
| ibrahem2024 | doi:10.3389/fmolb.2024.1444457 | Crossref record; Anticarcinogenic cationic peptides derived from tryptic hydrolysis of β-lactoglo |
| lv2025 | doi:10.1016/j.jmb.2025.169005 | Crossref record; iBitter-GRE: A Novel Stacked Bitter Peptide Predictor with ESM-2 and Multi-View  |
| nguyen2025 | doi:10.1186/s13321-025-01078-1 | Crossref record; xBitterT5: an explainable transformer-based framework with multimodal inputs for |
| ohsu2010 | doi:10.1074/jbc.m109.029165 | Crossref record; Involvement of the Calcium-sensing Receptor in Human Taste Perception |
| passaro2025 | doi:10.1101/2025.06.14.659707 | Crossref record; Boltz-2: Towards Accurate and Efficient Binding Affinity Prediction |
| pei2024 | doi:10.18653/v1/2024.findings-acl.71 | Crossref record; BioT5+: Towards Generalized Biological Understanding with IUPAC Integration and  |
| rathore2024 | doi:10.1016/j.compbiomed.2024.108926 | Crossref record; ToxinPred 3.0: An improved method for predicting the toxicity of peptides |
| yu2024 | doi:10.1016/j.foodchem.2023.137288 | Crossref record; Identification and prediction of milk-derived bitter taste peptides based on pep |

