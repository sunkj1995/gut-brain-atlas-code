import os
from pathlib import Path

DATA = Path(__file__).resolve().parent / 'plot_data'
OUTPUT = Path(os.environ.get('ATLAS_FIGURE_OUTPUT', 'figure_output')).resolve()
OUTPUT.mkdir(parents=True, exist_ok=True)
os.environ.setdefault('MPLCONFIGDIR', str(OUTPUT / 'matplotlib_cache'))
