"""Calculate per-frame residue-network K and C from one mdCATH HDF5 file.

The atom selection, validity checks, adjacency and clustering calculation are
transcribed from mdcath_subset_incremental_KC_workflow.ipynb, cells 8–9.
The input is opened read-only; this program never downloads or deletes data.
"""
import argparse
import csv
from pathlib import Path

import h5py
import numpy as np

TEMPERATURES = (320, 348, 379, 413, 450)
REPLICAS = (0, 1, 2, 3, 4)


def residue_atom_indices(pdb_text):
    residues, order = {}, []
    atom_index = -1
    for line in pdb_text.splitlines():
        if not (line.startswith('ATOM  ') or line.startswith('HETATM')):
            continue
        atom_index += 1
        atom, altloc, name = line[12:16].strip(), line[16:17].strip(), line[17:20].strip()
        if altloc not in ('', 'A'):
            continue
        key = (line[21:22], line[22:26], line[26:27])
        if key not in residues:
            residues[key] = {'resname': name, 'CA': None, 'CB': None}
            order.append(key)
        if atom in ('CA', 'CB'):
            residues[key][atom] = atom_index
    selected = []
    for key in order:
        item = residues[key]
        idx = item['CA'] if item['resname'] == 'GLY' else item['CB']
        if idx is None:
            idx = item['CA']
        if idx is None:
            raise ValueError(f'Residue {key} lacks both CB and CA')
        selected.append(idx)
    if not selected:
        raise ValueError('No residue coordinates found in embedded PDB text')
    return np.asarray(selected, dtype=int)


def network_k_c(points, cutoff):
    delta = points[:, None, :] - points[None, :, :]
    dist2 = np.einsum('ijk,ijk->ij', delta, delta)
    adjacency = dist2 < cutoff**2
    np.fill_diagonal(adjacency, False)
    a = adjacency.astype(np.int16)
    degree = a.sum(axis=1).astype(float)
    triangles_twice = np.einsum('ij,jk,ki->i', a, a, a, optimize=True).astype(float)
    denominator = degree * (degree - 1.0)
    local = np.divide(triangles_twice, denominator, out=np.zeros_like(degree), where=denominator > 0)
    return float(degree.mean()), float(local.mean())


def analyze(input_path, output_path, cutoff=7.0):
    input_path, output_path = Path(input_path), Path(output_path)
    if cutoff <= 0 or not np.isfinite(cutoff):
        raise ValueError('cutoff must be a positive finite number')
    if input_path.resolve() == output_path.resolve():
        raise ValueError('input and output must be different files')
    if output_path.exists():
        raise FileExistsError(f'Output already exists: {output_path}')
    if not output_path.parent.is_dir():
        raise ValueError(f'Output directory does not exist: {output_path.parent}')
    rows, rejected = [], 0
    with h5py.File(input_path, 'r') as h5:
        domains = list(h5.keys())
        if len(domains) != 1:
            raise ValueError(f'Expected exactly one domain group, found {len(domains)}')
        domain = domains[0]
        root = h5[domain]
        value = root['pdbProteinAtoms'][()]
        pdb = value.decode('utf-8', errors='replace') if isinstance(value, bytes) else (value.tobytes().decode('utf-8', errors='replace') if isinstance(value, np.ndarray) else str(value))
        selection = residue_atom_indices(pdb)
        missing = [f'{t}/{r}' for t in TEMPERATURES for r in REPLICAS if str(t) not in root or str(r) not in root[str(t)] or 'coords' not in root[str(t)][str(r)]]
        if missing:
            raise ValueError('Missing temperature/replica coordinates: ' + ', '.join(missing))
        for temp in TEMPERATURES:
            for replica in REPLICAS:
                for frame, xyz in enumerate(root[str(temp)][str(replica)]['coords']):
                    if not np.isfinite(xyz).all() or np.all(xyz == 0) or np.max(np.abs(xyz)) > 1.0e5:
                        rejected += 1
                        continue
                    k, c = network_k_c(np.asarray(xyz[selection], dtype=float), cutoff)
                    rows.append((temp, replica, k, c))
    # Exclusive creation protects existing results even if the path appeared during calculation.
    with output_path.open('x', newline='', encoding='utf-8') as out:
        writer = csv.writer(out)
        writer.writerow(('TEMP', 'REPLICA', 'K', 'C'))
        writer.writerows(rows)
    values = np.asarray(rows, dtype=float)
    if len(values):
        means = np.asarray([values[values[:, 0] == t, 2:4].mean(axis=0) for t in TEMPERATURES if np.any(values[:, 0] == t)])
        if len(means) == len(TEMPERATURES) and np.ptp(means[:, 0]) > 0 and means[:, 1].mean() != 0:
            ratio = (np.ptp(means[:, 1]) / means[:, 1].mean()) / (np.ptp(means[:, 0]) / means[:, 0].mean())
            print(f'Normalized C/K response from temperature means: {ratio:.12g}')
    print(f'{domain}: {len(rows)} valid frames, {rejected} rejected; wrote {output_path}')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('input', type=Path, help='mdCATH HDF5 domain trajectory')
    parser.add_argument('--output', required=True, type=Path, help='new CSV file; existing files are never overwritten')
    parser.add_argument('--cutoff', type=float, default=7.0, help='contact cutoff in Å (default 7)')
    args = parser.parse_args()
    analyze(args.input, args.output, args.cutoff)


if __name__ == '__main__':
    main()
