# Python implementation (teammate notebook)
Use a fresh Python 3.11 environment (recommended; original exact package versions are not pinned). From this folder:

```sh
python -m venv .venv
# Windows PowerShell: .venv\Scripts\Activate.ps1
# macOS/Linux: source .venv/bin/activate
python -m pip install -r requirements.txt
python -m jupyter lab
```
Open `Satellite_Orbit_Experiments_A_B.ipynb`, select the Python kernel in this environment, then execute cells in order. The original notebook is preserved with cached outputs and embedded SP3/cache; it creates `satellite_orbit_outputs/` in the working directory.

- Section 9: `RECOMPUTE_ALL=False` loads cached representative estimates. `True` recomputes 16 estimates. The repeated Monte Carlo section reads the saved pilot CSVs even with this switch: it is NOT a 300-trial runner.
- Section 20: `RUN_ABM_RECOMPUTE=False` replays saved messages; `True` invokes both estimators through the agent coordinator.
- Section 23: `STUDY_TRIALS=2` runs the sparse/dense covariance pilot; this is new computation even when representative cache mode is on. It runs eight paired trials total. Do not set 300 merely to view results. To view cached outputs without any computation, open the notebook and do not Run All.
- Python uses weighted least-squares initialization and Student-t independence MH, and ArviZ diagnostics. The improved MATLAB implementation uses a fixed hybrid kernel and basic R-hat/ESS screening. They are related, not identical algorithms.
- The notebook was not rerun end-to-end during packaging; actual cached pilot results are retained. Dependencies are unpinned because the original environment lockfile was not supplied. If Plotly widgets fail to display, try the JupyterLab browser or `pio.renderers.default = "notebook_connected"` with internet, or `browser` locally.

`Satellite_Orbit_Experiments_A_B.py` is a cell-marked source export for VS Code/Jupyter interactive use. Future imports were moved to its header. It has been syntax-checked, not executed. The notebook remains the canonical executable study.
