# Protein contact network transitions

Code and numerical data accompanying **“A contact-density transition with nearly invariant local organization defines protein folding and unfolding”**, by Ali Rana Atilgan and Canan Atilgan, accepted in *The Journal of Chemical Physics*.

The repository contains residue-network analyses, homopolymer collapse and native-centric Gō-model Monte Carlo notebooks, mdCATH trajectory analysis, saved data, and figure-reproduction workflows. The [figure provenance map](provenance/figure_data_map.csv) links manuscript figures to their sources and inputs.

## Installation

The direct dependencies in `requirements.txt` were installed and tested using Python 3.12.11 on macOS with Apple Silicon. Other platforms and future transitive dependency versions have not been independently tested.

```sh
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
```

## Reproduce figures from saved data

From the repository root, run one of the following. Output is written under `reproduction_work/` and `reproduced/`.

```sh
python reproduce.py figure1
python reproduce.py figure2
python reproduce.py figure3
python reproduce.py figure4
python reproduce.py figureS2
python reproduce.py figureS3
python reproduce.py figureS4
python analysis/collapse/plot_figure_s5_ramp_comparison.py  # Figure S1
python analysis/mdcath/plot_figure_s4_global_response.py    # Figure S5
```

The filenames of the last two scripts reflect earlier working versions; their outputs follow the manuscript numbering. The 7 Å Figure 2 workflow uses the full residue data for fitting but displays every twentieth background residue point at reduced resolution. Figure 3 uses the trial-layout cell of `Figure3_merged_revised.ipynb` with the accompanying `figure3_trial_layout.py`; the earlier reciprocal-response analysis is not the accepted manuscript's Figure 3. Consult the provenance map for manuscript numbering.

## Analyze a raw mdCATH trajectory

Obtain a domain HDF5 trajectory separately from [mdCATH](https://www.md-cath.com/). Supply a new output filename in an existing directory:

```sh
python analysis/mdcath/analyze_trajectory.py /path/to/mdcath_dataset_DOMAIN.h5 --output /path/to/new_results.csv
```

The program opens the input read-only and never downloads or deletes files; it refuses to overwrite an existing output. It requires five temperatures and five replicas, uses a 7 Å contact cutoff by default, and writes per-frame `TEMP,REPLICA,K,C` values and reports the normalized C/K response. Use `--help` for options. One domain is processed per invocation; the complete 811-domain raw-trajectory workflow has not been independently rerun.

## Simulation code and verification

The production simulation methods and parameters are in `source_notebooks/collapse_model_clean_with_exports_doublelength.ipynb` and `source_notebooks/go_model_clean_with_exports.ipynb`; their saved summaries, samples, fit data and parameter metadata are under `data/figure_inputs/`. These research notebooks preserve the original procedures and may require path adjustments before running outside the original working directory. The raw analysis notebook is retained for provenance and must not be run unchanged: it contains an original local path and an option that deletes raw files after successful processing. Use the portable command above for single-domain analysis.

Both Monte Carlo implementations were tested with short fixed-seed runs at two states; repeated runs gave identical results. **The production-length simulations were not rerun**, so these checks do not establish that a fresh production run will reproduce the saved summaries or independently confirm convergence. The supplied saved data were used to regenerate the manuscript's figures. As a raw trajectory check, all 12,500 frames of domain 3d4gE03 were reanalyzed and matched the saved frame table to numerical precision. The tests and their limits are documented in [provenance](provenance/figure_data_map.csv) and `check_raw_workflows.py`.

## Data, citation and license

`data/` provides the native-chain, mdCATH-domain and simulation summaries and selected figure inputs. `reproduction_work/` contains the cached inputs needed by the figure notebooks, including the representative 7q5v structure. Complete PDB structure collections and mdCATH trajectories are not redistributed. Source data and third-party material remain subject to their respective providers' terms.

Please cite the associated manuscript. Citation metadata are supplied in [CITATION.cff](CITATION.cff); publication details can be added when available. The existing [MIT license](LICENSE) applies to the code, not to third-party data.
