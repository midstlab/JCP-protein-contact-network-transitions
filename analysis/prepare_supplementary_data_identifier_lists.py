"""Create identifier-only supplementary data tables from the clean exports."""

from pathlib import Path

import pandas as pd


REPOSITORY = Path(__file__).resolve().parents[1]
DATA = REPOSITORY / "data"


def main() -> None:
    proteins = pd.read_csv(DATA / "protein_network_1525.csv")
    s1 = proteins[["protein_id", "PDB_id", "chain_id", "N"]].rename(
        columns={"N": "residue_count"}
    )
    s1.sort_values(["PDB_id", "chain_id"]).to_csv(
        DATA / "Supplementary_Data_S1_PDB_chains.csv", index=False
    )

    mdcath = pd.read_csv(DATA / "mdcath_811.csv")
    s2 = mdcath[
        [
            "domain_id",
            "cath_code",
            "cath_class",
            "cath_class_name",
            "architecture",
            "topology",
            "homologous_superfamily",
            "num_residues_x",
            "total_num_frames",
        ]
    ].copy()
    s2 = s2.rename(columns={"num_residues_x": "residue_count"})
    s2.insert(1, "PDB_id", s2["domain_id"].str.slice(0, 4).str.lower())
    s2.sort_values("domain_id").to_csv(
        DATA / "Supplementary_Data_S2_mdCATH_domains.csv", index=False
    )


if __name__ == "__main__":
    main()
