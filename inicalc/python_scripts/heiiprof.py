"""Python version of heiiprof.pro: plot the HeII line profiles of one or several models."""
from plot_lines import plot_lines


def heiiprof(mods, star='', layout=6, **kw):
    """layout: number of lines, 3, 6.
    Keywords (see plot_lines): ext, vsini, vmacro, resol, obscomp, vrad, vacuum, lamcomp, profcomp,
    color, pdf, lamc1, profc1."""
    # lines to be plotted
    if layout == 3:
        table = [('HEII4200', 'HeII4200'),
                 ('HEII4541', 'HeII4541'),
                 ('HEII4686', 'HeII4686')]
    elif layout == 6:
        table = [('HEII4200', 'HeII4200'),
                 ('HEII4541', 'HeII4541'),
                 ('HEII4686', 'HeII4686'),
                 ('HEII6406', 'HeII6406'),
                 ('HEII6527', 'HeII6527'),
                 ('HEII6683', 'HeII6683')]
    else:
        print('Wrong layout!')
        return

    lines, titles = zip(*table)
    return plot_lines(mods, star, lines, titles, **kw)
