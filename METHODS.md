# Entrapment analysis methods

Both at the peptide-level, the entrapment databases were generated using FDRBench with an entrapment ratio of 1 and by shuffling the sequences. At peptide-level, the databases were digested prior to the creation of the entrapment sequences. The digestion was done using trypsin and keeping only peptides longer than 6 a.a., shorter than of 31 a.a. and with a maximum of 2 miscleavages. Decoys were created by reversing both target and entrapment peptides.

The 3 different datasets were analyzed using TPP (Comet+PeptideProphet) and FragPipe (MSFragger+PeptideProphet from FragPipe) with the resulting entrapment databases. The q-values were calculated using 2 different methods and the FDP were calculated on the different q-value methods using FDRBench with default parameters and by sorting PSMs by q-values. Finally, peptide degeneracy was assessed and figures were generated using in-house scripts.
