"""Fixed-beam massive quark reactions with at least one final-state gluon."""
from pathlib import Path
import runpy

ORDER = runpy.run_path(str(Path(__file__).resolve().parent.parent/'compton-g/order.py'))


def channels():
    for block in ORDER['TASKS']:
        for legs in block:
            if 'G' in legs[2:]:
                yield legs
