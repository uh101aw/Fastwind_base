"""Python version of plt.pro: plot the temperature versus r, m or taur.
   Name changed to pltemp to avoid confusion with matplotlib plt"""
import matplotlib.pyplot as pyplot

from pldep import ipyth 


def pltemp(dat, taur=False, pdf=False):
    """dat: object from readmod; taur=True: x=taur without asking;
    pdf=True writes plot_t.pdf instead of showing the plot."""
    char = 'taur' if taur else input(' give in x=axis: r, m or taur: ')
    while char not in ('r', 'm', 'taur'):
        print(' Wrong Input')
        char = input(' give in x=axis: r, m or taur: ')

    if not ipyth():
        pyplot.ion()

    pyplot.figure()
    if char == 'r':
        x = dat.r
        nd = len(x)
        xmin = x[nd - 2] - 1.
        pyplot.semilogx(x - 1., dat.t, nonpositive='mask')
        pyplot.xlabel('r/Rstar - 1')
        pyplot.xlim(xmin, x[0])
    elif char == 'm':
        x = dat.m
        nd = len(x)
        xmin = x[1]
        pyplot.semilogx(x, dat.t, nonpositive='mask')
        pyplot.xlabel('m')
        pyplot.xlim(x[nd - 1], xmin)
    else:
        x = dat.taur
        nd = len(x)
        xmin = x[1]
        pyplot.semilogx(x, dat.t, nonpositive='mask')
        pyplot.xlabel('tau_Ross')
        pyplot.xlim(x[nd - 1], xmin)
    pyplot.title(dat.name)
    pyplot.ylabel('Temp [K]')

    if pdf:
        pyplot.savefig('plot_t.pdf')
        pyplot.close()
    else:
        pyplot.show()

