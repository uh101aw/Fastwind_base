"""Python version of plv.pro: plot the velocity versus r, m or taur."""
import matplotlib.pyplot as pyplot

from pldep import ipyth

def plv(dat, pdf=False):
    """dat: object from readmod; pdf=True writes plot_v.pdf instead of showing the plot."""
    vinf = float(input(' give in vinf (km/s): '))
    char = input(' give in x=axis: r, m or taur: ')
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
        pyplot.loglog(x - 1., dat.v * vinf, nonpositive='mask')
        pyplot.xlabel('r/Rstar -1')
        pyplot.xlim(xmin, x[0])
    elif char == 'm':
        x = dat.m
        nd = len(x)
        xmin = x[1]
        pyplot.loglog(x, dat.v * vinf, nonpositive='mask')
        pyplot.xlabel('m')
        pyplot.xlim(x[nd - 1], xmin)
    else:
        x = dat.taur
        nd = len(x)
        xmin = x[1]
        pyplot.loglog(x, dat.v * vinf, nonpositive='mask')
        pyplot.xlabel('tau_Ross')
        pyplot.xlim(x[nd - 1], xmin)
    pyplot.title(dat.name)
    pyplot.ylabel('v [km/s]')

    if pdf:
        pyplot.savefig('plot_v.pdf')
        pyplot.close()
    else:
        pyplot.show()
