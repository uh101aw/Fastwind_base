"""Python version of si2prof_new.pro: plot the SiII and SiIII line profiles of one or several models."""
import numpy as np

from plot_lines import plot_lines


def si2prof_new(mods, star='', layout=8, **kw):
    """layout: number of lines, 8, 12.
    Keywords (see plot_lines): ext, vsini, vmacro, resol, obscomp, vrad, vacuum, lamcomp, profcomp,
    color, pdf, lamc1, profc1."""
    # lines to be plotted
    if layout == 8:
        table = [('SiII4128', 'SiII 4128', 4124.0, 4132.0),
                 ('SiII4130', 'SiII 4130', 4126.0, 4136.0),
                 ('SiIII4552', 'SiIII 4552', 4549.0, 4557.0),
                 ('SiIII4567', 'SiIII 4567', 4564.0, 4572.0),
                 ('SiIII4574', 'SiIII 4574', 4571.0, 4579.0),
                 ('SiIII4813', 'SiIII 4813', 4809.0, 4817.0),
                 ('SiIII4819', 'SiIII 4819', 4816.0, 4824.0),
                 ('SiIII4829', 'SiIII 4829', 4825.0, 4833.0)]
    elif layout == 12:
        table = [('SiII4128', 'SiII 4128', 4124.0, 4132.0),
                 ('SiII4130', 'SiII 4130', 4126.0, 4136.0),
                 ('SiII5041', 'SiII 5041', 5039.0, 5043.0),
                 ('SiII5056', 'SiII 5056', 5054.0, 5058.0),
                 ('SiIII4552', 'SiIII 4552', 4549.0, 4557.0),
                 ('SiIII4567', 'SiIII 4567', 4564.0, 4572.0),
                 ('SiIII4574', 'SiIII 4574', 4571.0, 4579.0),
                 ('SiIII4716', 'SiIII 4716', 4714.0, 4718.0),
                 ('SiIII4813', 'SiIII 4813', 4809.0, 4817.0),
                 ('SiIII4819', 'SiIII 4819', 4816.0, 4824.0),
                 ('SiIII4829', 'SiIII 4829', 4825.0, 4833.0),
                 ('SiIII5739', 'SiIII 5739', 5737.0, 5742.0)]
    else:
        raise ValueError('Wrong layout!')

    lines, titles, lo, hi = zip(*table)
    xranges = np.array([lo, hi])                    # (2, no_lin)
    return plot_lines(mods, star, lines, titles, xranges, **kw)
