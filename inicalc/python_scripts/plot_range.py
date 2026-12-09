"""Python conversion of the IDL routine plot_range.pro."""

import os
import matplotlib.pyplot as plt
import numpy as np

from convol import convol
from readcol import readcol


def _in_ipython():
    """Return True if running inside an IPython / Jupyter environment."""
    try:
        from IPython import get_ipython
        return get_ipython() is not None
    except ImportError:
        return False


def _setup_figure(figsize=(12, 8), nrows=1, ncols=1):
    """Create a figure that updates cleanly in both IPython and standard Python."""
    fig, axes = plt.subplots(nrows=nrows, ncols=ncols, figsize=figsize)
    axes_arr = np.atleast_1d(axes).ravel()
    return fig, axes_arr


def _finalize_figure(fig, block=False):
    """Draw/show figure appropriately for IPython or standard Python shell."""
    fig.tight_layout()
    fig.canvas.draw_idle()
    if _in_ipython():
        plt.show(block=False)
        fig.canvas.flush_events()
    else:
        plt.show(block=block)


def plot_range(
    model,
    resoltheo,
    ext,
    modelcomp=None,
    theo=False,
    resol=10000.0,
    vsini=100.0,
    vmacro=20.0,
    show=True,
):
    """Read UV/optical model spectra, optionally convolve, and plot wavelength ranges.

    Parameters
    ----------
    model : str
        Directory path for the primary model.
    resoltheo : str
        Theoretical resolution string used in file names.
    ext : str
        File extension / suffix used in file names.
    modelcomp : str, optional
        Directory path for a comparison model to overplot.
    theo : bool, optional
        If True, read the two spectra and return immediately without convolution/plotting.
    resol : float, optional
        Instrumental resolving power passed to `convol` (default: 10000.0).
    vsini : float, optional
        Projected rotational velocity in km/s passed to `convol` (default: 100.0).
    vmacro : float, optional
        Macroturbulence velocity in km/s passed to `convol` (default: 20.0).
    show : bool, optional
        Whether to display the figures (default: True).

    Returns
    -------
    dict
        Dictionary containing `lam1`, `prof1`, `lam2`, `prof2` (and comparison
        arrays `lam1c`, `prof1c`, `lam2c`, `prof2c` when `modelcomp` is provided).
    """
    path1 = os.path.join(model, f"OUT.UV_00900_02000__{resoltheo}_{ext}")
    path2 = os.path.join(model, f"OUT.UV_03400_07000__{resoltheo}_{ext}")

    lam1, prof1 = readcol(path1, fmt="X,F,X,F,X", silent=True)
    lam2, prof2 = readcol(path2, fmt="X,F,X,F,X", silent=True)

    result = {
        "lam1": lam1,
        "prof1": prof1,
        "lam2": lam2,
        "prof2": prof2,
    }

    if theo:
        return result

    if resol is None:
        resol = 10000.0
    if vsini is None:
        vsini = 100.0
    if vmacro is None:
        vmacro = 20.0

    lam1c = prof1c = None
    lam2c = prof2c = None

    if modelcomp:
        path1c = os.path.join(modelcomp, f"OUT.UV_00900_02000__{resoltheo}_{ext}")
        lam1c, prof1c = readcol(path1c, fmt="X,F,X,F,X", silent=True)

    lam1, prof1 = convol(lam1, prof1, vsini=vsini, vmacro=vmacro, resol=resol)
    if modelcomp:
        lam1c, prof1c = convol(lam1c, prof1c, vsini=vsini, vmacro=vmacro, resol=resol)

    if show:
        if not _in_ipython():
            plt.ion()

        # Figure 1 (analogous to IDL window, 1 with !p.multi=[0, 1, 2])
        fig1, axes1 = _setup_figure(figsize=(12, 8), nrows=2, ncols=1)
        uv_ranges = [(900.0, 1500.0), (1500.0, 2000.0)]
        for ax, (xmin, xmax) in zip(axes1, uv_ranges):
            ax.plot(lam1, prof1, label=model)
            if modelcomp:
                ax.plot(lam1c, prof1c, color="C1", label=modelcomp)
            ax.set_xlim(xmin, xmax)
            ax.set_ylim(0.0, 2.0)
            ax.set_xlabel("Wavelength (A)")
            ax.set_ylabel("Flux")
            if modelcomp:
                ax.legend(loc="best")

        _finalize_figure(fig1, block=False)

    # Re-read and convolve second range (matching IDL routine structure)
    lam2, prof2 = readcol(path2, fmt="X,F,X,F,X", silent=True)
    if modelcomp:
        path2c = os.path.join(modelcomp, f"OUT.UV_03400_07000__{resoltheo}_{ext}")
        lam2c, prof2c = readcol(path2c, fmt="X,F,X,F,X", silent=True)

    lam2, prof2 = convol(lam2, prof2, vsini=vsini, vmacro=vmacro, resol=resol)
    if modelcomp:
        lam2c, prof2c = convol(lam2c, prof2c, vsini=vsini, vmacro=vmacro, resol=resol)

    result.update({
        "lam1": lam1,
        "prof1": prof1,
        "lam2": lam2,
        "prof2": prof2,
    })
    if modelcomp:
        result.update({
            "lam1c": lam1c,
            "prof1c": prof1c,
            "lam2c": lam2c,
            "prof2c": prof2c,
        })

    if show:
        # Figure 0 (analogous to IDL window, 0 with !p.multi=[0, 1, 3])
        fig0, axes0 = _setup_figure(figsize=(12, 8), nrows=3, ncols=1)
        y1 = float(np.min(prof2))
        y2 = float(np.max(prof2))
        opt_ranges = [(3400.0, 5200.0), (5200.0, 7000.0), (4600.0, 4750.0)]
        for ax, (xmin, xmax) in zip(axes0, opt_ranges):
            ax.plot(lam2, prof2, label=model)
            if modelcomp:
                ax.plot(lam2c, prof2c, color="C1", label=modelcomp)
            ax.set_xlim(xmin, xmax)
            ax.set_ylim(y1, y2)
            ax.set_xlabel("Wavelength (A)")
            ax.set_ylabel("Flux")
            if modelcomp:
                ax.legend(loc="best")

        # In a non-IPython Python shell, block on the final show so windows stay open
        _finalize_figure(fig0, block=not _in_ipython())

    return result
