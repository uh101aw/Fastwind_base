"""Common part of hprof, heiprof, heiiprof, si2prof_new and si3prof_new: plot the profiles of the
given lines of one or several models into the panels of one figure."""
import functools
import math
from types import SimpleNamespace

import numpy as np
import matplotlib.pyplot as pyplot

from plfcl import plfcl
from plot_profiles import plot_profiles, oplot
from readcol import readcol
from readmod import readmod
from refrac import refrac


@functools.lru_cache(maxsize=None)
def screen_size():
    """Screen size in pixels; None if not available (no tkinter, no display).
    Only determined once (a temporary Tk window is opened for that)."""
    try:
        import tkinter
        root = tkinter.Tk()
        root.withdraw()
        size = root.winfo_screenwidth(), root.winfo_screenheight()
        root.destroy()
        return size
    except Exception:
        return None


def close_with_return(figs):
    """Pressing Return in the window of one of the figures closes all these figures."""
    nums = [fig.number for fig in figs]             # numbers only: the function holds no reference to the figures
    def on_key(event):
        if event.key == 'enter':
            for num in nums:
                pyplot.close(num)
    for fig in figs:
        fig.canvas.mpl_connect('key_press_event', on_key)


def grid(n):
    """Number of rows and columns for n panels: as few rows as possible (3 columns, from 3 rows on more)."""
    nrow = min(math.ceil(n / 3), 3)
    ncol = math.ceil(n / nrow)
    return nrow, ncol


def plot_lines(mods, star, lines, titles, xranges=None, ext=None,
               vsini=0., vmacro=0., resol=0., obscomp=None, vrad=0., vacuum=False,
               lamcomp=None, profcomp=None, fcl=False, color=False, pdf=None,
               lamc1=None, profc1=None, screen=0.5, show=True, shape=None):
    """lines, titles: names of the line files (OUT.<line><ext>) and the titles of the panels;
    xranges: x ranges of the lines, array (2, no_lin) (used with observed profile only).
    The panels (lines, plus fcl) are arranged by grid().
    mods: directory (or list of directories) of the models, the first one is the main model.
    ext: list of extensions, e.g. ['0', 'ESC'] ('0': none); if not given, asked for.
    vsini, vmacro, resol: for convolution
    obscomp: file with two columns (lamobs, profobs) of an observed profile, or 'oplot' to use
        lamcomp, profcomp;  vacuum: observed wavelengths are vacuum;  vrad: radial velocity (km/s)
    fcl: also plot fcl into the next panel;  color: plot in color, else with line styles
    pdf: name of a pdf file; if given, the plot is written there instead of being shown
    lamc1, profc1: second comparison profile
    screen: the figure covers at most this fraction of the screen (in x and y; the size in pixels is reduced
        via the dpi, so that the proportions are kept); None: no limit.  Only when shown on the screen (not with pdf)
    show: if False, the figure is neither shown nor saved (the caller does that) and is returned;
        otherwise nothing is returned (a returned figure would be displayed once more by an IPython console)
    shape: (nrow, ncol) of the panels; default: as few rows as possible, see grid()
    """
    # make and check arrays for model(s) and extension(s)
    cat = [mods] if isinstance(mods, str) else list(mods)
    no_mod = len(cat)

    # modify extensions so that appropriate
    if ext is None:
        ext = []
        for i in range(no_mod):
            print('model ', cat[i])
            print('Which extensions shall be processed?')
            print('standard [RET]  --  _ESC [e]  --  _VTxxx [xxx]  --  _ESC_VTxxx [exxx]')
            extension = input().strip()
            dummy = len(extension)
            if dummy == 1:
                extension = '_ESC'
            if dummy == 3:
                extension = '_VT' + extension
            if dummy == 4:
                extension = '_ESC_VT' + extension[1:4]
            ext.append(extension)
    else:
        ext = [ext] if isinstance(ext, str) else list(ext)
        if len(ext) != no_mod:
            print('Dimension of models and extensions not consistent!')
            return
        ext = ['' if e == '0' else '_' + e.strip() for e in ext]

    # observed/comparison profiles
    wobs = None
    pobs = None
    if obscomp:
        if obscomp == 'oplot':
            wobs = np.asarray(lamcomp)
            pobs = np.asarray(profcomp)
        else:
            wobs, pobs = readcol(obscomp, 'D,D', silent=True)     # lamobs, profobs

        if vacuum:
            wobs = refrac(wobs)

        if vrad:
            wobs = wobs * (1. - vrad / 2.99792e5)

    dat = SimpleNamespace(star=star, cat=cat, ext=ext,
                          vsini=vsini, vmacro=vmacro, resol=resol,
                          lines=list(lines), titles=list(titles))

    nrow, ncol = shape if shape else grid(len(lines) + (1 if fcl else 0))
    figsize = (4 * ncol, 3.3 * nrow)
    dpi = pyplot.rcParams['figure.dpi']
    size = screen_size() if screen and not pdf else None
    if size:                                    # dpi must be set when the figure (window) is created
        dpi = min(dpi, screen * size[0] / figsize[0], screen * size[1] / figsize[1])
    fig, axes = pyplot.subplots(nrow, ncol, figsize=figsize, dpi=dpi)

    # plot all profiles
    plot_profiles(dat, wobs, pobs, color, xranges=xranges, lamc1=lamc1, profc1=profc1)

    nused = len(lines)
    if fcl:
        a = [readmod(c + '/OUT_TOT', ' ') for c in cat]
        maxclf = max(m.fcl.max() for m in a)
        pyplot.sca(fig.axes[len(lines)])
        plfcl(a[0], plv=True, panel=True)
        for i in range(1, no_mod):
            oplot(a[i].v, a[i].fcl, i, color)
        pyplot.ylim(0, maxclf + 1)
        nused = nused + 1
    for ax in fig.axes[nused:]:                     # panels not used
        ax.axis('off')

    fig.tight_layout()
    if not show:
        return fig
    if pdf:
        pyplot.savefig(pdf)
        pyplot.close()
    else:
        close_with_return([fig])
        print('To close the figure, press Return in the figure window.')
        pyplot.show()
