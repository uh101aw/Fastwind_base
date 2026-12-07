"""Python version of the IDL function bnue.pro."""
import numpy as np


def bnue(t, lam, blow=1., bup=1.):
    """Planck function B_nu(T) (cgs); t in K, lam in Angstrom.

    The optional factors blow, bup (default 1) enter as blow/bup * exp(h nu/kT).
    """
    t = np.asarray(t, dtype=np.float64)
    lam = np.asarray(lam, dtype=np.float64)
    # a1 = 3.97297e8 / lam**3
    a1 = 3.973e8 / lam**3
    # a2 = np.exp(1.4388563e8 / (t * lam))
    a2 = np.exp(1.4388e8 / (t * lam))
    return a1 / (blow / bup * a2 - 1.)
