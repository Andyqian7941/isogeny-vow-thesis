"""Reproduce the single 432-version experiment and its summaries."""
from pathlib import Path
import subprocess
import sys

base = Path(__file__).resolve().parent
if __name__ == '__main__':
    subprocess.run([sys.executable, 'refined.py',
                    '--config', '10007,32,3', '--config', '100003,40,5',
                    '--config', '1000000007,48,7', '--curves', '3',
                    '--versions', '24', '--memory', '64', '--maps', 'canonical',
                    '--modes', 'prefix,bernoulli', '--walk-length', '40',
                    '--nonbacktracking', '--output', 'observations.csv'],
                   cwd=base, check=True)
    subprocess.run([sys.executable, 'summarize.py', 'observations.csv'], cwd=base, check=True)
