"""Export the mdCATH domain manifest and saved network-response statistics.

This extraction does not process or redistribute mdCATH trajectories.
"""

from pathlib import Path

import pandas as pd


ROOT = Path(__file__).resolve().parents[3]
OUT = Path(__file__).resolve().parents[2] / "data" / "mdcath_811.csv"


def main():
    manifest = pd.read_csv(ROOT / "mdcath_subset_KC_work/summary/Supplementary_Data_mdCATH_812.csv")
    response = pd.read_csv(ROOT / "mdcath_subset_KC_work/summary/all_domain_CK_statistics.csv")
    output = manifest.merge(response, on="domain_id", how="left", validate="one_to_one")
    output = output.dropna(subset=["relative_C_to_K_change"]).copy()
    output.sort_values("domain_id").to_csv(OUT, index=False)


if __name__ == "__main__":
    main()
