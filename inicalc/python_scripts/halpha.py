"""Python version of halpha.pro: plot the emergent profile of a line (H-alpha) from a table file."""
import numpy as np
import matplotlib.pyplot as pyplot

from convol import convol
from rtabprof import rtabprof


def halpha(file, vsini=None, resol=None, vmacro=None, compmin=None, compmax=None,
           xnoself=False, wo=None, po=None, vdop=None, xrange=(0., 0.), title='', xticks=4,
           pdf=False, panel=False):
    """Returns x, y, ew of the (convolved) profile.

    vsini, resol, vmacro: if one of them is given, the profile is convolved (convol)
    compmin, compmax: the y range is extended to include these values
    xnoself: if True, the x range is not restricted to the line, but set to xrange
    xrange: x range if xnoself=True; (0, 0): automatic (like !x.range in IDL)
    wo, po: observed profile (numpy arrays); extends the y range (points within xrange)
    vdop: not used (as in the IDL routine)
    title: title of the plot (like !p.title in IDL)
    xticks: maximum number of intervals on the x axis (like XTICKS in IDL); reduce it if the labels overlap
    pdf=True writes plot_halpha.pdf instead of showing the plot
    panel=True draws into the current panel (axes) prepared by the caller, e.g. hprof
    (no new figure, no show/pdf)
    """
    x, y, ew = rtabprof(file, 161, 6, 3, 5)

    vrot = 0.
    if vsini:
        vrot = vsini

    if vsini or resol or vmacro:
        x, y = convol(x, y, resol=resol, vsini=vrot, vmacro=vmacro)
    min1 = y.min()
    max1 = y.max()

    if compmin:
        min1 = min(min1, compmin)
    if compmax:
        max1 = max(max1, compmax)

    if not xnoself:
        dim = len(y)
        for i in range(1, dim):
            if abs(1. - y[i]) > .0015:
                break
        else:
            i = 1                           # in case nothing has been found (too weak a line)
        lammax = x[i - 1]
        for i in range(dim - 2, 0, -1):
            if abs(1. - y[i]) > .0015:
                break
        else:
            i = dim - 2                     # in case nothing has been found (too weak a line)
        lammin = x[i + 1]
        xrange = (lammax, lammin)

    if wo is not None:
        sel = (wo > xrange[0]) & (wo < xrange[1])
        if sel.any():
            min1 = min(min1, po[sel].min())
            max1 = max(max1, po[sel].max())

    if not panel:
        pyplot.figure()
    pyplot.plot(x, y, color='black')
    if xrange[0] != xrange[1]:
        pyplot.xlim(xrange)
    pyplot.ylim(min1, max1)
    pyplot.ticklabel_format(useOffset=False)     # no offset notation (1e-5 + 9.999e-1) for weak lines
    pyplot.locator_params(axis='x', nbins=xticks)    # not too many x tick labels
    pyplot.title(title)
    pyplot.xlabel('lambda (A)')
    pyplot.ylabel('emergent profile')

    ewst = f'{ew:8.3f}'
    # st = 'e.w. = ' + ewst + ' (A)'
    st = ewst
    pyplot.text(0.05, 0.90, st, transform=pyplot.gca().transAxes)

    if not panel:
        pyplot.tight_layout()                        # room for the wider tick labels
        if pdf:
            pyplot.savefig('plot_halpha.pdf')
            pyplot.close()
        else:
            pyplot.show()
    return x, y, ew
