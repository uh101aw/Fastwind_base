"""Python version of si3prof_new.pro: plot the SiIII and SiIV line profiles of one or several models."""
import numpy as np

from plot_lines import plot_lines


def si3prof_new(mods, star='', layout=8, **kw):
    """layout: number of lines, 8, 14.
    Keywords (see plot_lines): ext, vsini, vmacro, resol, obscomp, vrad, vacuum, lamcomp, profcomp,
    color, pdf, lamc1, profc1."""
    # lines to be plotted
    if layout == 8:
        table = [('SiIII4552', 'SiIII 4552', 4549.0, 4557.0),
                 ('SiIII4567', 'SiIII 4567', 4564.0, 4572.0),
                 ('SiIII4574', 'SiIII 4574', 4571.0, 4579.0),
                 ('SiIII4813', 'SiIII 4813', 4809.0, 4817.0),
                 ('SiIII4819', 'SiIII 4819', 4816.0, 4824.0),
                 ('SiIII4829', 'SiIII 4829', 4825.0, 4833.0),
                 ('SiIV4116', 'SiIV 4116', 4112.0, 4120.0),
                 ('SiIV4212', 'SiIV 4212', 4208.0, 4216.0)]
    elif layout == 14:
        table = [('SiIII4552', 'SiIII 4552', 4549.0, 4557.0),
                 ('SiIII4567', 'SiIII 4567', 4564.0, 4572.0),
                 ('SiIII4574', 'SiIII 4574', 4571.0, 4579.0),
                 ('SiIII4716', 'SiIII 4716', 4714.0, 4718.0),
                 ('SiIII4813', 'SiIII 4813', 4809.0, 4817.0),
                 ('SiIII4819', 'SiIII 4819', 4816.0, 4824.0),
                 ('SiIII4829', 'SiIII 4829', 4825.0, 4833.0),
                 ('SiIII5739', 'SiIII 5739', 5737.0, 5742.0),
                 ('SiIV4089', 'SiIV 4089', 4087.0, 4091.0),
                 ('SiIV4116', 'SiIV 4116', 4112.0, 4120.0),
                 ('SiIV4212', 'SiIV 4212', 4208.0, 4216.0),
                 ('SiIV4950', 'SiIV 4950', 4948.0, 4952.0),
                 ('SiIV6667', 'SiIV 6667', 6665.0, 6670.0),
                 ('SiIV6701', 'SiIV 6701', 6699.0, 6703.0)]
    else:
        raise ValueError('Wrong layout!')

    lines, titles, lo, hi = zip(*table)
    xranges = np.array([lo, hi])                    # (2, no_lin)
    return plot_lines(mods, star, lines, titles, xranges, **kw)
