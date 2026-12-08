"""Export the manuscript's final native-structure table from its saved outputs.

Run this script from the original analysis workspace, not from the repository
alone. It does not recalculate residue networks or refit any model.
"""

from pathlib import Path

import pandas as pd


ROOT = Path(__file__).resolve().parents[3]
OUT = Path(__file__).resolve().parents[2] / "data" / "protein_network_1525.csv"


def read_network(path, suffix):
    table = pd.read_csv(ROOT / path)
    table["protein_id"] = table["pdb_stem"].str.lower() + "_" + table["chain"].astype(str)
    return table.rename(columns={
        "pdb_stem": "PDB_id", "chain": "chain_id", "K": f"K_{suffix}",
        "C": f"C_{suffix}", "L": f"L_{suffix}", "Rg": f"Rg_{suffix}",
        "X": f"X_{suffix}", "lnC": f"lnC_{suffix}", "s_Gamma": f"s_Gamma_{suffix}",
    })


def main():
    network_12 = read_network("protein_network_12A.csv", "12A")
    network_7 = read_network("protein_network_7A.csv", "7A")
    residuals = pd.read_csv(ROOT / "figure2_12A_constitutive_residuals.csv").rename(
        columns={"L_pred": "L_pred_12A", "e": "residual_12A", "Z_net": "Z_net_12A"}
    )
    residuals["protein_id"] = residuals["protein_id"].str.lower()
    cv = pd.read_csv(ROOT / "figure2_12A_constitutive_cv_local_calibration.csv").rename(
        columns={"L_pred_CV": "L_pred_CV_12A", "e_CV": "residual_CV_12A"}
    )
    cv["protein_id"] = cv["protein_id"].str.lower()

    keep_12 = ["protein_id", "PDB_id", "chain_id", "N", "K_12A", "C_12A", "L_12A", "Rg_12A", "X_12A", "lnC_12A", "s_Gamma_12A"]
    keep_7 = ["protein_id", "K_7A", "C_7A", "L_7A", "Rg_7A", "X_7A", "lnC_7A", "s_Gamma_7A"]
    keep_resid = ["protein_id", "L_pred_12A", "residual_12A", "Z_net_12A"]
    keep_cv = ["protein_id", "L_pred_CV_12A", "residual_CV_12A", "local_residual_percentile", "local_robust_z"]

    output = network_12[keep_12].merge(network_7[keep_7], on="protein_id", how="left")
    output = output.merge(residuals[keep_resid], on="protein_id", how="left")
    output = output.merge(cv[keep_cv], on="protein_id", how="left")
    output.sort_values("protein_id").to_csv(OUT, index=False)


if __name__ == "__main__":
    main()
