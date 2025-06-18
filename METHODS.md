# Entrapment analysis methods

Both at the peptide- and the protein-level, the entrapment databases were generated using FDRBench with an entrapment ratio of 1 and by shuffling the sequences. At peptide-level, the databases were digested prior to the creation of the entrapment sequences, whereas at the protein-level, the sequences were digested after entrapment sequences were generated. The digestion was done using trypsin and keeping only peptides longer than 6 a.a., shorter than of 31 a.a. and with a maximum of 2 miscleavages. Decoys were created by reversing both target and entrapment peptides.

The 3 different datasets were analyzed using IonBot with the resulting entrapment databases. The q-values were calculated using three different methods and the FDP were calculated on the different q-value methods using FDRBench with default parameters and by sorting PSMs by q-values. Finally, peptide degeneracy was assessed and figures were generated using in-house scripts.

NOTE:
I mention we used 3 different methods to calculate the q-value, but I guess that depending on the results we will select only the best. So maybe we will need to change that sentence. Also, I did not mention that we tested the grouping methods on mass shifts and PTMs for the same reason, but maybe we want to still mention it? I'm not sure
