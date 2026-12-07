"""Python version of the IDL procedure readmod.pro."""
import os
import numpy as np
import matplotlib.pyplot as pyplot
from scipy.io import FortranFile


from bnue import bnue
from readcol import readcol

from pldep import pldep
from plfcl import plfcl
from plifrac_met import plifrac_met
from plifrac import plifrac
from plrho import plrho
from plsic import plsic
from pltemp import pltemp
from plv import plv
from plxne import plxne

class ModelData:
    """Replaces the IDL structure dat; the tags are attributes:

# %%
    name, dir, r, v, dvdr, rho, p, t, xne, grad, taur, m, levnam, dep, ifrac,

    lam, fnue, hnue, trad, tradapp, rtau1, fcl  (+ occ, indrec, occng if requested)

    The index order is the same as in IDL, e.g. dep[ilev, id], ifrac[ion, iel, id]
    (the arrays are stored in Fortran order like in IDL).
    """


def readf(f, n):
    """Like IDL readf into a float array: read n numbers (free format)."""
    x = []
    while len(x) < n:
        x += next(f).split()
    return np.array(x, dtype=np.float32)


def readmod(file, star, rmax=120., occnum=False, occng_cmf=False):
    # additional Hnue, assuming rmax=120 srnom!!!!

    dat = ModelData()
    dirname = os.path.dirname(file)

    with open(file) as f:
        nd, kel, kis, nlev, ifre = [int(i) for i in next(f).split()]
        print('file ', file, ' successfully read')

        dat.name = star
        dat.dir = dirname or '.'
        dat.r = readf(f, nd)
        dat.v = readf(f, nd)
        dat.dvdr = readf(f, nd)
        dat.rho = readf(f, nd)
        dat.p = readf(f, nd)
        dat.t = readf(f, nd)
        dat.xne = readf(f, nd)
        dat.taur = readf(f, nd)
        dat.taur[0] = dat.taur[1] / 2.
        dat.m = readf(f, nd)
        dat.m[0] = dat.m[1] / 2.
        dat.levnam = np.array([next(f).rstrip('\n') for i in range(nlev)])
        dat.dep = readf(f, nlev * nd).reshape((nlev, nd), order='F')
        dat.ifrac = readf(f, (kis + 1) * kel * nd).reshape((kis + 1, kel, nd), order='F')
        dat.lam = readf(f, ifre)
        dat.fnue = readf(f, ifre)

        corr = np.log10(np.float32(rmax)**2 / (4. * np.pi))
        dat.hnue = dat.fnue + corr
        dat.trad = readf(f, ifre)

        hnue1 = bnue(dat.trad, dat.lam) / 4.
        maxerr = np.max(np.abs(np.log10(hnue1) - dat.hnue))

        if maxerr > 0.01:
            print('check rmax (presumably not 120)')
            return dat

        # for newer files
        rest = f.read().split()
        if rest:
            dat.fcl = np.array(rest[:nd], dtype=np.float32)
        else:
            dat.fcl = np.ones(nd, dtype=np.float32)

    file1 = os.path.join(dirname, 'GRAD.OUT')
    if os.path.exists(file1):
        dummy, i, grad = readcol(file1, 'A,I,F', silent=True)
        if len(grad) != nd:
            raise ValueError(' error in dim(grad)')
        dat.grad = grad
    else:
        dat.grad = np.zeros(nd, dtype=np.float32)

    file1 = os.path.join(dirname, 'FLUXCONT')
    with open(file1) as f:
        char = f.readline()
    if 'R(TAU=1)' not in char:
        dat.rtau1 = np.zeros(ifre, dtype=np.float32)
        dat.tradapp = np.zeros(ifre, dtype=np.float32)
    else:
        i, lam, logfnue, trad, trad1, rthin, lthin, rtau1 = readcol(file1, ncol=8, silent=True)
        if len(rtau1) != ifre:
            print(' error in dim(rtau1)')
            return dat
        dat.rtau1 = rtau1
        dat.tradapp = trad

    if occnum:
        dat.occ = np.fromfile(os.path.join(dirname, 'NLTE_POP'), count=nlev * nd)
        dat.occ = dat.occ.reshape((nlev, nd), order='F')
        print('NLTE_POP successfully stored into tag occ(', nlev, ',', nd, ')')

    if occng_cmf:
        natom = 30
        nion = 9
        nrec = 149
        nlev = 50

        with FortranFile(os.path.join(dirname, 'LINE_LIST_MERGED')) as g:
            rec = g.read_record(np.int32)
        ntot, lwion, lwion1 = rec[:3]
        dat.indrec = rec[3:].reshape((natom, nion), order='F')

        with FortranFile(os.path.join(dirname, 'OCCNG')) as g:
            rec = g.read_record(np.uint8)
        # record = met_imin(natom,nd), met_imax(natom,nd) (4 byte each), then occng
        dat.occng = rec[2 * 4 * natom * nd:].view(np.float64).reshape((nrec, nlev, nd), order='F')
        print('file OCCNG successfully read, output in variables indrec and occng')

    return dat
