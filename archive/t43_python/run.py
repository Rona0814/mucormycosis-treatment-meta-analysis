#!/usr/bin/env python3
import argparse
import os
from pathlib import Path
import subprocess
import sys


def main():
    root = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser(description='Reproduce the archived T43 main analysis.')
    parser.add_argument(
        '--output-dir', type=Path, default=root / 'reproduced',
        help='Directory for regenerated CSV and PNG files (default: main/reproduced).',
    )
    output = parser.parse_args().output_dir.resolve()
    environment = dict(os.environ, MUCOR_MAIN_OUTPUT_DIR=str(output))
    for script in ('T43_analysis.py', 'T43_table1_robins_grade.py', 'T43_prisma.py', 'T43_figures.py'):
        subprocess.run([sys.executable, str(root / 'code' / script)], env=environment, check=True)
    print(f'Regenerated T43 outputs: {output}')


if __name__ == '__main__':
    main()
