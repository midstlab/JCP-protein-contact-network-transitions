"""Run copied analysis notebooks against the bundled saved inputs.

Usage: python reproduce.py figure1|figure2|figureS2|figure3|figure4|figureS3
Run from any directory. Outputs are written to reproduction_work/ and reproduced/.
"""
from pathlib import Path
import os
import sys
import nbformat
from nbclient import NotebookClient

ROOT = Path(__file__).resolve().parent
WORK = ROOT / 'reproduction_work'
FIG3 = ROOT / 'data' / 'figure_inputs'
OUT = ROOT / 'reproduced'
OUT.mkdir(exist_ok=True)
os.environ.setdefault('MPLBACKEND', 'Agg')
# The standard kernelspec invokes "python" via PATH. Ensure its kernel uses
# the same environment as this runner, including when invoked as .venv/bin/python.
os.environ['PATH'] = str(Path(sys.executable).absolute().parent) + os.pathsep + os.environ.get('PATH', '')
choices = {
    'figure1': ('Figure1_protein_network_geometry.ipynb', WORK),
    'figure2': ('figure2_cutoff_flexible.ipynb', WORK),
    'figureS2': ('figure2_cutoff_flexible.ipynb', WORK),
    'figure3': ('Figure3_merged_revised.ipynb', FIG3),
    'figure4': ('unfolding_analyses_executed.ipynb', WORK),
    'figureS3': ('supplementary_L_vs_Rg.ipynb', WORK),
    'figureS4': ('mdCATH_Supplementary_Data_and_CATH_examples_executed.ipynb', WORK),
}
if len(sys.argv) != 2 or sys.argv[1] not in choices:
    raise SystemExit(__doc__)
key = sys.argv[1]
name, work = choices[key]
nb = nbformat.read(ROOT / 'source_notebooks' / name, as_version=4)
if key == 'figure2':
    for cell in nb.cells:
        if cell.cell_type == 'code':
            cell.source = cell.source.replace('RC = 12.0                # contact cutoff', 'RC = 7.0                # contact cutoff')
            cell.source = cell.source.replace('(ck["k"] >= 10)', '(ck["k"] >= 2)').replace('local[local["k"] >= 10]', 'local[local["k"] >= 2]')
            cell.source = cell.source.replace('np.linspace(1.1, 2.2, 400)', 'np.linspace(2.0, 3.5, 400)').replace('xx_A = np.linspace(\n    1.1,\n    2.2,', 'xx_A = np.linspace(\n    2.0,\n    3.5,').replace('xx_B = np.linspace(\n    -0.65,\n    -0.2,', 'xx_B = np.linspace(\n    -1.0,\n    -0.6,')
            # A smaller output keeps the large residue scatter practical in a notebook run.
            cell.source = cell.source.replace('dpi=600, bbox_inches="tight"', 'dpi=150')
            cell.source = cell.source.replace('plt.show()', "plt.close('all')")
            if 'FIGURE 2 — COMPLETE FINAL PLOTTING BLOCK' in cell.source:
                cell.source = 'assert np.max(np.abs(C_predicted)) < 10, "Unstable residue fit produces extreme predicted clustering"\n' + cell.source
                for old, new in [('np.arange(1.2, 2.21, 0.2)', 'np.arange(2.0, 3.51, 0.4)'), ('set_xlim(1.1, 2.2)', 'set_xlim(2.0, 3.5)'), ('set_ylim(1.0, 6.5)', 'set_ylim(2.0, 10.0)'), ('set_xlim(-0.65, -0.2)', 'set_xlim(-1.0, -0.6)'), ('set_ylim(-1.8, -0.7)', 'set_ylim(-1.0, -0.6)'), ('np.arange(-0.6, -0.19, 0.1)', 'np.arange(-1.0, -0.59, 0.1)'), ('np.arange(-1.8, -0.69, 0.1)', 'np.arange(-1.0, -0.59, 0.1)'), ('set_xlim(8.0, 62.0)', 'set_xlim(1.6, 17.0)'), ('np.arange(10, 61, 10)', 'np.arange(2, 17, 2)')]:
                    cell.source = cell.source.replace(old, new)
                cell.source = cell.source.replace('local_display["k"]', 'local_display.iloc[::20]["k"]').replace('local_display["c"]', 'local_display.iloc[::20]["c"]')
if key == 'figure3':
    # The trial-layout cell matches the image embedded in the accepted document;
    # the later Hill-layout cell is a different visual composition.
    for cell in nb.cells:
        if cell.cell_type == 'code' and 'from figure3_trial_layout import draw_figure3_trial' in cell.source:
            cell.source = cell.source.replace('plt.show()', f'fig.savefig({str(OUT / "Figure3.png")!r}, dpi=300, bbox_inches="tight", facecolor="white")\nplt.show()')
if key == 'figureS4':
    # Precomputed frame tables are bundled; do not download raw trajectories.
    for cell in nb.cells:
        if cell.cell_type == 'code' and cell.source.startswith('HF_BASE ='):
            cell.source = 'print("Using bundled frame tables; raw trajectory downloads disabled.")'
def report_cell(cell, cell_index, **kwargs):
    if cell.cell_type == 'code':
        print(f'Running notebook cell {cell_index}', flush=True)

NotebookClient(nb, timeout=600, kernel_name='python3', resources={'metadata': {'path': str(work)}}, on_cell_start=report_cell).execute()
nbformat.write(nb, OUT / f'{key}_executed.ipynb')
print(f'Completed {key}; executed notebook saved in {OUT}')
