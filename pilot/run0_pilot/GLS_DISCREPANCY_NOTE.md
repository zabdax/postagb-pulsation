# GLS discrepancy note

IRAS 07134+1005 moved from 38.42 d in Gate 1b to 52.95 d in Gate 1c because Gate 1b used a period window centred on the Paper IX P1=29 d (roughly 19 to 44 d), while Gate 1c used a wider 20 to 300 d window that selects a stronger low-frequency alias/secondary peak near 53 d; with 164 V epochs and known closely spaced periods plus shocks, the dominant peak is window-dependent rather than a pipeline error.

The GLS implementation itself is verified: IRAS 22272+5435 matches Paper IX Pall to 0.01% and IRAS 22223+4327 matches P1/Pall to 0.33%. IRAS 05341+0852 has only 41 V epochs in VizieR table3 and therefore correctly fails the frozen min_clean_epochs_per_stream=80 QC cut until the manual ML CSVs or earlier published tables are added.
