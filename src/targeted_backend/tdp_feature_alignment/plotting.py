"""Visualization of OpenMS RT transform effect; not an independent alignment algorithm."""
from __future__ import annotations

from pathlib import Path


def save_qc(source_rts: dict[str, list[float]], aligned_rts: dict[str, list[float]], output: Path) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np
    fig, axs = plt.subplots(1, 2, figsize=(12, 4.5), layout="constrained")
    for run, orig in source_rts.items():
        corrected = aligned_rts[run]
        if not orig:
            continue
        shift = np.asarray(corrected) - np.asarray(orig)
        xs = np.asarray(orig)
        order = np.argsort(xs)
        axs[0].scatter(xs[::max(1, len(xs)//1500)], np.asarray(corrected)[::max(1, len(xs)//1500)],
                       label=run, s=3, alpha=0.5)
        axs[1].plot(xs[order], shift[order], label=run, linewidth=1)
    axs[0].set(xlabel="Original apex RT (min)", ylabel="Aligned apex RT (min)",
               title="OpenMS RT transformations")
    axs[1].set(xlabel="Original apex RT (min)", ylabel="Aligned − original RT (min)",
               title="RT correction by run")
    for ax in axs:
        ax.grid(alpha=0.2)
    if len(source_rts) <= 12:
        axs[1].legend(fontsize=8)
    output.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output, dpi=160)
    plt.close(fig)
