# mdCATH unfolding analysis

`analyze_trajectory.py` processes one externally obtained mdCATH HDF5 trajectory read-only. See the root README for usage and verification. `plot_figure_s4_global_response.py` plots the saved aggregate response (manuscript Figure S5).

Input: `mdcath_subset_KC_work/summary/Supplementary_Data_mdCATH_812.csv` and `all_domain_CK_statistics.csv` from the original workspace.

The saved aggregate includes 811 analyzed domains. One of the 812 manifest entries has no saved response row and is excluded. The underlying trajectories use five temperatures and five replicas.

`export_clean_dataset.py` is a historical extraction script requiring files from the original workspace; it is not needed for the portable trajectory command or the included saved table.
