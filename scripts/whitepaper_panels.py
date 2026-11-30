"""Write standalone publication figures from their original plotting axes."""

from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.text import Text


def save_panels(directory, panels):
    paths = []
    for axis, title, stem in panels:
        if title:
            axis.set_title(title, loc="left", fontsize=14, weight="bold", pad=12)
        for label in axis.figure.findobj(Text):
            if label.get_text():
                label.set_fontsize(max(label.get_fontsize(), 10))
        path = Path(directory) / f"{stem}.png"
        axis.figure.savefig(path, dpi=190, bbox_inches="tight", pad_inches=0.18, facecolor="white")
        plt.close(axis.figure)
        paths.append(path)
    return tuple(paths)
