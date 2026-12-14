"""R3 SPEI6 with a pre-evaluation normal: applies code/calibration12.py (imported unmodified, as cal60_r3.py) to a
spei_prior R3 run. Usage (repo root): python3 code/robustness/spei_prior_cal60.py <spei_prior | spei_prior_acotado>
Output: results/robustness/A/<run>/cal60/ (CUANTILES_RECALIBRADOS.csv and calibration12 by-products)."""
import os, sys, shutil
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]; A = ROOT / 'results/robustness/A'
RUN = ROOT / 'results/_runs/p1verif_20261128T2231'
d = A / sys.argv[1]; assert sys.argv[1] in ('spei_prior', 'spei_prior_acotado')
src = d / '_cal_input/resultados'; src.mkdir(parents=True, exist_ok=True)
shutil.copyfile(d / 'R3_PRONOSTICOS.csv', src / 'pronosticos_cuantiles.csv')
shutil.copyfile(RUN / 'r/resultados/pronosticos_colas.csv', src / 'pronosticos_colas.csv')
os.environ['P12_OLD'] = str(src.parent); sys.argv = ['calibration12.py', str(d / 'cal60')]
sys.path.insert(0, str(ROOT / 'code'))
import calibration12  # noqa: F401  (runs the unmodified script)
