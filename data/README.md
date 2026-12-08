# Data files

- `protein_network_1525.csv`: one row per connected 12 Å protein chain. It carries final 12 Å quantities and 7 Å values where the chain is in the common matched subset. Nine 12 Å-only chains therefore have missing 7 Å fields.
- `mdcath_811.csv`: 811 mdCATH domains with complete saved network-response statistics.
- `collapse_summary.csv`: final attraction-strength summary used for collapse-model plots.
- `go_summary.csv`: final temperature summary used for native-centric Gō-model plots.

The representative 7q5v coordinate file is included under `reproduction_work/pdb_mmcif/`; the complete PDB collection and raw mdCATH trajectories are not included. See the root README and `provenance/figure_data_map.csv` for source and panel-specific provenance.
