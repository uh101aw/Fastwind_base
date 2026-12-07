"""Python version of heiprof.pro: plot the HeI line profiles of one or several models."""
import numpy as np

from plot_lines import plot_lines


def heiprof(mods, star='', layout=6, **kw):
    """layout: number of lines, 4, 6, 8; always 2 columns: left the triplet lines, right the singlet lines.
    Keywords (see plot_lines): ext, vsini, vmacro, resol, obscomp, vrad, vacuum, lamcomp, profcomp,
    color, pdf, lamc1, profc1."""
    # lines to be plotted, row by row: triplet (left), singlet (right)
    if layout == 4:
        table = [('HEI4026', 'HeI4026', 4010.0, 4040.0),
                 ('HEI4387', 'HeI4387', 4380.0, 4395.0),
                 ('HEI4471', 'HeI4471', 4460.0, 4480.0),
                 ('HEI4922', 'HeI4922', 4915.0, 4930.0)]
    elif layout == 6:
        table = [('HEI4026', 'HeI4026', 4010.0, 4040.0),
                 ('HEI4387', 'HeI4387', 4380.0, 4395.0),
                 ('HEI4471', 'HeI4471', 4460.0, 4480.0),
                 ('HEI4922', 'HeI4922', 4915.0, 4930.0),
                 ('HEI4713', 'HeI4713', 4705.0, 4720.0),
                 ('HEI6678', 'HeI6678', 6670.0, 6685.0)]
    elif layout == 8:
        table = [('HEI4026', 'HeI4026', 4010.0, 4040.0),
                 ('HEI4387', 'HeI4387', 4380.0, 4395.0),
                 ('HEI4471', 'HeI4471', 4460.0, 4480.0),
                 ('HEI4922', 'HeI4922', 4915.0, 4930.0),
                 ('HEI4713', 'HeI4713', 4705.0, 4720.0),
                 ('HEI6678', 'HeI6678', 6670.0, 6685.0),
                 ('HEI5875', 'HeI5875', 5865.0, 5885.0),
                 ('HEI5048', 'HeI5048', 5040.0, 5055.0)]
    else:
        raise ValueError('Wrong layout!')

    lines, titles, lo, hi = zip(*table)
    xranges = np.array([lo, hi])                    # (2, no_lin)
    return plot_lines(mods, star, lines, titles, xranges, shape=(layout // 2, 2), **kw)
