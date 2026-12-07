"""Python version of plfcl.pro: plot the clumping factor fcl versus r, v or taur."""
import matplotlib.pyplot as pyplot

from pldep import ipyth


def plfcl(dat, plr=False, plv=False, pltaur=False, comp=None, pdf=False, panel=False):
    """dat: object from readmod; comp: second model, overplotted (dashed).
    pdf=True writes plot_fcl.pdf instead of showing the plot;
    panel=True draws into the current panel (axes) prepared by the caller (no new figure, no show/pdf)."""
    if not (plr or plv or pltaur):
        print(' Wrong Input')
        return

    if not panel:
        if not ipyth():
            pyplot.ion()
        pyplot.figure()

    if plr:
        x = dat.r
        nd = len(x)
        x1 = x[1]
        x = x * 120. / x1
        pyplot.semilogx(x, dat.fcl, color='black')
        pyplot.xlabel('r/R(taur=2/3)')
        pyplot.xlim(x[nd - 1], x[0])
        if comp is not None:
            pyplot.plot(comp.r * 120. / comp.r[1], comp.fcl, color='purple', linestyle='--')
    elif plv:
        x = dat.v
        pyplot.plot(x, dat.fcl, color='black')
        pyplot.xlabel('v(r)/vinf')
        if comp is not None:
            pyplot.plot(comp.v, comp.fcl, color='purple', linestyle='--')
    else:
        x = dat.taur
        xmin = x[1]
        pyplot.semilogx(x, dat.fcl, color='black')
        pyplot.xlabel('tau_Ross')
        pyplot.xlim(1., xmin)
        if comp is not None:
            pyplot.plot(comp.taur, comp.fcl, color='purple', linestyle='--')
    pyplot.title(dat.name)
    pyplot.ylabel('f_cl')

    if not panel:
        if pdf:
            pyplot.savefig('plot_fcl.pdf')
            pyplot.close()
        else:
            pyplot.show()
#            if not ipyth():
#                pyplot.ioff()

