"""Small raw-input smoke tests; these do not reproduce production sampling."""
from pathlib import Path
import argparse
import nbformat
import numpy as np
import pandas as pd
import h5py

ROOT = Path(__file__).resolve().parent

def load_cells(name, indices, env):
    nb = nbformat.read(ROOT / 'source_notebooks' / name, as_version=4)
    for i in indices:
        exec(compile(nb.cells[i].source, f'{name}:cell{i}', 'exec'), env)

def models():
    a = {}
    load_cells('collapse_model_clean_with_exports_doublelength.ipynb', range(1, 13), a)
    a.update(n_equil_sweeps=10, n_sample_sweeps=100, sample_every=10, n_blocks=5,
             epsilon_grid=np.array([0.0, 0.8]))
    first, samples = a['run_collapse_simulation']()
    again, _ = a['run_collapse_simulation']()
    pd.testing.assert_frame_equal(first, again)
    assert len(first) == 2 and len(samples) == 20 and np.isfinite(first[['K','C','Rg']]).all().all()
    print('Collapse: two states; 10 equilibration and 100 sampling sweeps; fixed-seed repeat identical.')
    b = {}
    load_cells('go_model_clean_with_exports.ipynb', range(1, 7), b)
    source = nbformat.read(ROOT / 'source_notebooks/go_model_clean_with_exports.ipynb', as_version=4).cells[7].source
    exec(compile(source.split('\ndf, df_sample_trace =')[0], 'go_model:cell7', 'exec'), b)
    b.update(n_equil_sweeps=10, n_sample_sweeps=100, sample_every=10, n_blocks=5,
             temperature_grid=np.array([0.5, 1.7]), record_every=50)
    first, samples = b['run_go_simulation'](record_every=50)
    again, _ = b['run_go_simulation'](record_every=50)
    pd.testing.assert_frame_equal(first, again)
    assert len(first) == 2 and len(samples) == 4 and np.isfinite(first[['K','C','Q','Rg']]).all().all()
    print('Gō: two states; 10 equilibration and 100 sampling sweeps; fixed-seed repeat identical.')

def trajectory(path, all_frames=False):
    env = {'np': np, 'pd': pd, 'h5py': h5py, 'Path': Path}
    load_cells('mdcath_subset_incremental_KC_workflow.ipynb', [8], env)
    saved = pd.read_csv(ROOT / 'data/figure_inputs/3d4gE03_byT.csv')
    worst = 0.0
    tested = 0
    with h5py.File(path, 'r') as h5:
        root = h5['3d4gE03']
        pdb = env['decode_pdb_bytes'](root['pdbProteinAtoms'][()])
        selection = env['cb_or_gly_ca_indices'](pdb)
        for temp in [320, 348, 379, 413, 450]:
            for replica in range(5):
                saved_group = saved[(saved.TEMP == temp) & (saved.REPLICA == replica)].reset_index(drop=True)
                coords = root[str(temp)][str(replica)]['coords']
                valid_index = 0
                frame_count = coords.shape[0] if all_frames else min(10, coords.shape[0])
                for frame in range(frame_count):
                    xyz = coords[frame]
                    if not env['frame_is_valid'](xyz):
                        continue
                    k, c = env['network_K_C'](np.asarray(xyz[selection], dtype=float), cutoff=7.0)
                    worst = max(worst, abs(k - saved_group.loc[valid_index, 'K']), abs(c - saved_group.loc[valid_index, 'C']))
                    valid_index += 1
                    tested += 1
                if all_frames:
                    assert valid_index == len(saved_group), f'frame count mismatch for {temp}/{replica}'
    assert worst < 1e-12, f'maximum difference {worst}'
    print(f'mdCATH: {tested} raw frames across 5 temperatures and 5 replicas; maximum K/C difference {worst:.3g}.')

if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--trajectory', type=Path, required=True)
    parser.add_argument('--all-frames', action='store_true')
    args = parser.parse_args()
    models()
    trajectory(args.trajectory, all_frames=args.all_frames)
