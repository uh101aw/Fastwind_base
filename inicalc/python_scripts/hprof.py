"""Python version of hprof.pro: plot the profiles of H-eps ... H-alpha (or H-gamma ... H-alpha)
of one or several models."""
from plot_lines import plot_lines


def hprof(mods, star='', layout=5, **kw):
    """layout: number of lines, 3 (H_gamma ... H_alpha) or 5 (H_eps ... H_alpha);
    fcl=True plots fcl in an additional panel.
    Keywords (see plot_lines): ext, vsini, vmacro, resol, obscomp, vrad, vacuum, lamcomp, profcomp,
    fcl, color, pdf, lamc1, profc1."""
    # lines to be plotted
    if layout == 3:
        table = [('HGAMMA', 'H_gamma'), ('HBETA', 'H_beta'), ('HALPHA', 'H_alpha')]
    elif layout == 5:
        table = [('HEPS', 'H_eps'), ('HDELTA', 'H_delta'), ('HGAMMA', 'H_gamma'),
                 ('HBETA', 'H_beta'), ('HALPHA', 'H_alpha')]
    else:
        print('Wrong layout!')
        return

    lines, titles = zip(*table)
    return plot_lines(mods, star, lines, titles, **kw)
