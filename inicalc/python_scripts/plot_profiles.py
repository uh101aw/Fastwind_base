"""Python version of plot_profiles.pro: plot the line profiles of all models into the panels
of the current figure (panel i = line i)."""
import os
import numpy as np
import matplotlib.pyplot as pyplot

from convol import convol
from halpha import halpha
from irlines import irlines
from rtabprof import rtabprof

# colors for the models 0, 1, 2, ... (instead of profcolor), observed and comparison profile
COLORS = ['black', 'red', 'blue', 'green', 'orange', 'magenta']
COLOR_OBS = 'green'
COLOR_COMP = 'purple'
# IDL line styles 0 to 5: solid, dotted, dashed, dash-dot, dash-dot-dot-dot, long dashes
LINESTYLES = ['-', ':', '--', '-.', (0, (3, 1, 1, 1, 1, 1)), (0, (8, 3))]

MAX_TITLE = 30        # maximum number of characters of a title: model name + ': ' + name of the line


def make_title(star, line, extra=''):
    """Title of a panel; if it is too long, the model name is shortened to 6 characters followed by '...'."""
    if len(star) > 6 and len(star) + 2 + len(line) + len(extra) > MAX_TITLE:
        star = star[:6] + '...'
    return (star + ': ' if star else '') + line + extra


def oplot(x, y, k, color):
    """Overplot the curve of model k, in color or with line style k."""
    if color:
        pyplot.plot(x, y, color=COLORS[k % len(COLORS)])
    else:
        pyplot.plot(x, y, color='black', linestyle=LINESTYLES[k % len(LINESTYLES)])


def plot_profiles(dat, wobs, pobs, color=False, xranges=None, ir=False, lband=None,
                  lamc1=None, profc1=None):
    """dat: object made by hprof; wobs, pobs: observed profile (None: no observed profile).
    xranges: x ranges of the lines, array (2, no_lin).  lband: for ir (object with resol, wobs1)."""
    obscomp = wobs is not None

    no_mod = len(dat.cat)
    no_lin = len(dat.lines)

    vsini = dat.vsini
    vmacro = dat.vmacro
    resol = dat.resol

    # loop over all lines
    for i in range(no_lin):

        li = dat.lines[i]
        resol1 = resol
        lam = wobs
        # sort out lband lines (for ir)
        if lband is not None:
            if li in ('BRALPHA', 'BRALPHA1', 'PFGAMMA', 'HEI370'):
                if resol:
                    resol1 = lband.resol
                lam = lband.wobs1

        print(li, '  resol=', resol1)
        title = make_title(dat.star, dat.titles[i])
        pyplot.sca(pyplot.gcf().axes[i])            # panel i

        curves = []
        for k in range(1, no_mod):
            file = dat.cat[k] + '/OUT.' + dat.lines[i] + dat.ext[k]
            if os.path.exists(file):
                x1, y1, ew = rtabprof(file, 161, 6, 3, 5)
                if vsini != 0 or vmacro != 0 or resol1 != 0:
                    x1, y1 = convol(x1, y1, resol=resol1, vsini=vsini, vmacro=vmacro)
                if ir:
                    x1 = x1 / 10000.
            else:
                print(file, ' does not exist')
                x1 = np.array([0., 1.])
                y1 = np.array([1., 1.])
            curves.append((x1, y1))

        if no_mod > 1:
            miny = min(y1.min() for x1, y1 in curves)
            maxy = max(y1.max() for x1, y1 in curves)
        else:
            miny = 1.
            maxy = 1.

        file = dat.cat[0] + '/OUT.' + dat.lines[i] + dat.ext[0]
        if not os.path.exists(file):
            print(file, ' does not exist')
            pyplot.title(make_title(dat.star, dat.titles[i], ' not calc.'))
            pyplot.xlim(0., 1.)
            pyplot.ylim(0.9, 1.1)
            continue

        if not ir:
            # optical path (original values, resol1 and lam not needed)
            kw = dict(vsini=vsini, resol=resol, vmacro=vmacro, compmin=miny, compmax=maxy,
                      title=title, panel=True)
            if obscomp:
                kw.update(wo=wobs, po=pobs)
                # xranges only used with observed profile (as in the IDL routine)
                if xranges is not None:
                    kw.update(xnoself=True, xrange=xranges[:, i])
            halpha(file, **kw)
        else:
            # ir path (with resol1 and lam)
            kw = dict(vsini=vsini, resol=resol1, vmacro=vmacro, compmin=miny, compmax=maxy,
                      xrange=xranges[:, i], title=title)
            if obscomp:
                kw.update(wo=lam, po=pobs)
            irlines(file, **kw)

        for k in range(1, no_mod):
            oplot(curves[k - 1][0], curves[k - 1][1], k, color)

        if obscomp:
            if not color:
                pyplot.plot(lam, pobs, color='black', linewidth=3)
                if lamc1 is not None:
                    pyplot.plot(lamc1, profc1, color='black', linewidth=3, linestyle=':')
            else:
                pyplot.plot(lam, pobs, color=COLOR_OBS)
                if lamc1 is not None:
                    pyplot.plot(lamc1, profc1, color=COLOR_COMP)
