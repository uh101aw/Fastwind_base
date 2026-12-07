"""Python version of refrac.pro: vacuum to air wavelengths."""
import numpy as np


def refrac(lam):
    """Input lam (vacuum) [Angstrom], returns lam (air) [Angstrom]; only for lambda > 2000."""
    lam = np.array(lam, dtype=np.float64)
    b = lam > 2000.

    sig2 = (10000. / lam[b])**2
    n = 643.28 + 294981. / (146. - sig2) + 2554. / (41. - sig2)
    n = 1. + n * 1.e-7
    lam[b] = lam[b] / n
    return lam
