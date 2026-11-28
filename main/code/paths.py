import os
from pathlib import Path


CODE = Path(__file__).resolve().parent
ROOT = CODE.parent
DATA = ROOT / 'data'
OUTPUT = Path(os.environ.get('MUCOR_MAIN_OUTPUT_DIR', ROOT / 'reproduced')).resolve()

if OUTPUT == ROOT or any(
    OUTPUT.is_relative_to(directory) for directory in (DATA, CODE, ROOT / 'reference')
):
    raise ValueError('Choose an output directory outside the archived inputs, results, and code.')

OUTPUT.mkdir(parents=True, exist_ok=True)
