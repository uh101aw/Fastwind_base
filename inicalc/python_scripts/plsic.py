"""Python version of plsic.pro: plot the line source function in units of the continuum source function."""
import numpy as np
import matplotlib.pyplot as pyplot

from bnue import bnue
from pldep import get_user_input,  ipyth


def plsic(dat, pdf=False):
    """dat: object from readmod; asks for the departure coefficients of the lower and upper level
    (index as in IDL, starting with 0) and for the wavelength (A).
    Returns sl1 = S_line/Bnue(Trad) as a function of depth, and bic = Bnue(Trad).
    pdf=True writes plot_sic.pdf instead of showing the plot."""
    pyplot.close('plsic')                              # window of a previous run

    while True:
        print('input idl no of departure of lower level')
        inp_n1 = get_user_input("Departure lower level:")
        print(f"User entered: {inp_n1}")
        if not inp_n1:
            print(' Cancelled or empty input')
            continue
        try:
            n1 = int(inp_n1)
            break
        except ValueError:
            print(' Wrong input')

    while True:
        print('input idl no of departure of upper level')
        inp_n2 = get_user_input("Departure upper level:")
        print(f"User entered: {inp_n2}")
        if not inp_n2:
            print(' Cancelled or empty input')
            continue
        try:
            n2 = int(inp_n2)
            break
        except ValueError:
            print(' Wrong input')

    while True:
        print('give in wavelength in A')
        inp_xlam = get_user_input("Wavelength in A:")
        print(f"User entered: {inp_xlam}")
        if not inp_xlam:
            print(' Cancelled or empty input')
            continue
        try:
            xlam = float(inp_xlam)
            break
        except ValueError:
            print(' Wrong input')

    j = np.argsort(dat.lam)                         # lam is decreasing in the model files
    trad = np.interp(xlam, dat.lam[j], dat.trad[j])
    print(' radiation temperature at', xlam, '(A) = ', trad, '(K)')
    bic = bnue(trad, xlam)
    sl = bnue(dat.t, xlam, blow=dat.dep[n1, :], bup=dat.dep[n2, :])
    x = dat.taur
    nd = len(x)
    xmin = x[1]
    sl1 = sl / bic

    if not ipyth():
        pyplot.ion()

    fig, ax = pyplot.subplots(num='plsic')             # the window is opened when the inputs are finished
    ax.semilogx(x, sl1)
    ax.set_xlim(x[nd - 1], xmin)
    ax.set_title(dat.name)
    ax.set_xlabel('tau_Ross')
    ax.set_ylabel('S_Line/Bnue(Trad)')
    ax.plot(x, np.ones(nd), color='C0', linestyle=':')

    if pdf:
        fig.savefig('plot_sic.pdf')
        pyplot.close(fig)
    else:
        pyplot.show()

    return sl1, bic
