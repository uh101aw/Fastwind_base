"""Python version of convol.pro.

Convolution of a spectrum with a rotational profile (vsini), a radial-tangential
macroturbulence profile (vmacro) and a Gauss profile (vdop, ainst, resol), using FFT.

ALL UNITS IN ANGSTROM OR km/s!

Version 2.0 of the IDL routine: allows convolution for large ranges, now accounting for
lambda-dependent delta lambda (using the overlap-add method).
Modified version of older routines by Reetz, Fuhrmann and Haser.
"""
import numpy as np
from scipy.special import erf

CLIGHT = 299792.5
MAX_RESOL = 60000


def convol(sx, sy, vdop=None, ainst=None, resol=None, vsini=None, beta=1.5, vmacro=None,
           message=False, original=False):
    """Returns cx, cy: the convolved spectrum (wavelengths must increase).

    vsini          rotational velocity (km/s), folding done first; beta: limb darkening
    vmacro         macroturbulence (km/s), assuming vmac_t = vmac_r (Gray)
    vdop           Gauss profile, Doppler velocity (km/s)
    ainst          Gauss profile, FWHM (A)
    resol          Gauss profile, resolution lambda/delta lambda
                   (vdop, ainst, resol: only one of them, priority ainst, resol, vdop)
    message        print more information
    original       remap the result finally on the original wavelength grid
    """
    rsmpl_fac = 0.7
    if not beta:
        beta = 1.5

    sx = np.asarray(sx, dtype=np.float64)
    sy = np.asarray(sy, dtype=np.float64)
    sxx = sx
    syy = sy
    n = len(sxx)
    nn = n
    rdst = (sxx[n - 1] - sxx[0]) / (n - 1)          # resampling distance

    if rdst < 0.:
        raise ValueError('decreasing wavelengths, wrong order!')

    intp = False

    # handle not equidistant wavelength vectors
    dsx = np.abs(np.diff(sxx))
    rdst_min = dsx.min()
    rdst_max = dsx.max()
    meanw = 0.5 * (sxx[0] + sxx[n - 1])
    eps = meanw / MAX_RESOL
    diff = abs(rdst_max - rdst_min)
    not_eqdist = diff > eps

    if message:
        print('Max(dlam): ', diff)
    if not_eqdist:
        if message:
            print('Spectrum is not equidistant: RDMIN= ', rdst_min, ', RDMAX= ', rdst_max)
        rdst = max(rdst_min * rsmpl_fac, eps)
        intp = True
        nn = (sxx[n - 1] - sxx[0]) / rdst

    xpow = np.log2(nn)
    ipow = int(xpow)

    if ((2 < ipow <= 14) or intp) and (xpow - ipow) != 0.:
        ipow = ipow + 1
        nn_x = 2 ** ipow
        if (nn / nn_x > rsmpl_fac) and not not_eqdist:
            nn = nn_x * 2
        else:
            nn = nn_x

        rdst = (sxx[n - 1] - sxx[0]) / (nn - 1)
        sxx = np.arange(nn) * rdst + sx[0]
        syy = np.interp(sxx, sx, sy)

        if message:
            print('Resampled grid with resampling distance: ', rdst)
            print(f'Resampled spectrum has {nn:6d} points')

    elif diff / rdst_max > 0.1:
        if rdst != (sxx[n - 1] - sxx[0]) / (n - 1) or nn != n:
            raise ValueError('something rotten in resampling')

        sxx = np.arange(nn) * rdst + sx[0]
        syy = np.interp(sxx, sx, sy)

        if message:
            print('Resampled grid (with old n) and resampling distance: ', rdst)
            print('previous rdst_min/max = ', rdst_min, rdst_max)
            print(f'Resampled spectrum has {nn:6d} points')

    nn = int(nn)
    rat = sxx[nn - 1] / sxx[0]                       # rat > 1.1: piecewise convolution
    lambda0 = (sxx[nn - 1] + sxx[0]) / 2.

    # the foldings, in the order: rotation, macroturbulence, Gauss
    steps = []
    if vsini:
        if vsini >= 5.:
            steps.append(('vsini', (vsini, beta)))
        else:
            print(' vsini too low, no rotational convolution performed')

    if vmacro:
        steps.append(('vmacro', (vmacro,)))

    if vdop or ainst or resol:
        # all relations re-checked, OK! (Jo, August 2015)
        fac = 2. * np.sqrt(np.log(2.))

        if ainst:
            dlam_dop = ainst / fac
            vdop = dlam_dop * CLIGHT / lambda0
        elif resol:
            vdop = CLIGHT / (resol * fac)
            dlam_dop = vdop * (lambda0 / CLIGHT)
        else:
            dlam_dop = vdop * (lambda0 / CLIGHT)

        resol = CLIGHT / (vdop * fac)
        if resol > MAX_RESOL:
            print(' HiRes anyway, not convolution necessary')
        else:
            min_cnr = 5
            max_cnr = int(nn * 0.8)

            if message:
                if rat > 1.1:
                    print('LONG INTERVAL!')
                    print('following variables evaluated at', lambda0)
                    print('during calculation, lambda-dependent dlam_dop accounted for')
                print(f'Vdop={vdop:7.3f}km/s  <=>{dlam_dop:7.3f}A')
                print(f'FWHM={fac * vdop:7.3f}km/s  <=>{fac * dlam_dop:7.3f}A')
            cnr = int(4. * dlam_dop / rdst) + 1
            if max_cnr <= cnr:
                percent = cnr / nn * 100.
                print('Gauss profile is very large:' + f'{percent:6.2f}'
                      + '% of spectrum points are forming the profile')
            if min_cnr >= cnr:
                print('Gauss profile is very small: only ' + f'{cnr:4d}'
                      + ' data points are forming the profile')

            # width in A: constant if given as FWHM (ainst), else proportional to lambda
            steps.append(('resol', (vdop, ainst / fac if ainst else None)))

    for kind, par in steps:
        if rat > 1.1:
            syy = convol_piecewise(sxx, syy, rdst, kind, par)
        else:
            # standard path for not too long wavelength ranges
            px = (np.arange(nn) - nn // 2) * rdst
            py = response(kind, px, lambda0, par)
            syy = conv_spec(sxx, syy, px, py)

    if original:
        return sx, np.interp(sx, sxx, syy)
    return sxx, syy


def response(kind, px, lam0, par):
    """Response function py(px) of the convolution at wavelength lam0 (zero outside its half width)."""
    spi = np.sqrt(np.pi)

    if kind == 'vsini':                         # rotation, Unsoeld profile
        vsini, beta = par
        dlam_max = vsini * (lam0 / CLIGHT)
        xx = np.clip(px / dlam_max, -1., 1.)
        xx_2 = xx * xx
        py = (2. * np.sqrt(1 - xx_2) / np.pi + (1 - xx_2) * beta / 2.) / (1 + 2 * beta / 3.)
        return py / dlam_max

    if kind == 'vmacro':                        # radial-tangential macroturbulence
        mr = par[0] * (lam0 / CLIGHT)
        xx = np.abs(px) / mr
        py = 2. / spi / mr * (np.exp(-xx**2) + spi * xx * (erf(xx) - 1.))
        py[xx > 6.] = 0.
        return py

    vdop, dlam_fixed = par                      # Gauss profile
    dlam_dop = dlam_fixed if dlam_fixed else vdop * (lam0 / CLIGHT)
    xx = px / dlam_dop
    py = np.exp(-xx**2) / (spi * dlam_dop)
    py[np.abs(xx) > 6.] = 0.
    return py


def halfwidth(kind, lam0, par):
    """Half width (A) of the response function at wavelength lam0."""
    if kind == 'vsini':
        return par[0] * (lam0 / CLIGHT)
    if kind == 'vmacro':
        return 6. * par[0] * (lam0 / CLIGHT)
    vdop, dlam_fixed = par                      # factor 6: function goes down to ~1.e-16
    return 6. * (dlam_fixed if dlam_fixed else vdop * (lam0 / CLIGHT))


def conv_spec(sx, sy, px, py):
    """Convolution of sy(sx) with the response function py(px) (centered) by FFT.

    No zero padding applied, however sufficient precision also at end points.
    The response function is centered, not wrapped around, since referred to the
    central frequency of the signal.
    """
    n = len(sx)
    shft = n // 2
    tty = (sy[0] + sy[n - 1]) / 2.              # constant offset, subtracted for accuracy
    sy_t = sy - tty
    cy = np.roll(np.fft.ifft(np.fft.fft(sy_t) * np.fft.fft(py)), shft)
    cy = (sx[n - 1] - sx[0]) / (n - 1) * cy     # renorming result of convolution
    return cy.real + tty


def convol_piecewise(sxx, syy, rdst, kind, par):
    """Piecewise convolution, such that delta lambda (propto lambda) does not vary too much
    (at maximum, 10% change in lambda allowed).

    Algorithm according to the 'overlap-add-method', normalized in such a way as to
    provide identical results with the standard method (conv_spec).
    """
    nn = len(sxx)
    rat = sxx[nn - 1] / sxx[0]
    name = kind
    if kind == 'vsini' and par[0] < 20.:
        print('vrot < 20 km/s')
        print('PIECEWISE CONVOLUTION MIGHT PRODUCE ERRONEOUS RESULTS!!!')
        print('proceed at own risk')

    nseg = (rat - 1.) / 0.1                     # minimum number of segments (float)
    lmax = int(nn / nseg) + 1                   # maximum length of intervals
    imax = int(round(np.log2(nn)))

    # M(max) from the largest wavelength; length m of the response function
    m = 2 * int(halfwidth(kind, sxx[nn - 1], par) / rdst) + 1

    # calculate l such that n is a power of two
    iout = 0
    for i in range(1, imax):
        if 2**i - m + 1 <= lmax:
            iout = i
    l = 2**iout - m + 1
    n = l + m - 1

    if l > nn // 2:
        raise ValueError(f'{l} > {nn // 2}')
    if l < m:
        raise ValueError(f'{l} < {m} segment length lower than response, reduce {name}')
    if (sxx[l - 1] - sxx[0]) > 0.1 * sxx[0]:
        raise ValueError('interval too large')
    print('lambda min/max = ', sxx[0], sxx[nn - 1], ' nn = ', nn)
    print('piecewise convolution (' + name + ') with', nn // l + 1, ' segments')
    print('L = ', l, ' and N = ', n)

    px = (np.arange(n) - n // 2) * rdst
    y = np.zeros(nn + m - 1)
    tty = (syy[0] + syy[nn - 1]) / 2.           # average offset
    dx = (sxx[nn - 1] - sxx[0]) / (nn - 1)      # renormalization constant

    # to apply the overlap-add method, the response function has to be located at the begin
    # of the array (otherwise, overlap at both sides of segments): use the broadest function
    py = response(kind, px, sxx[nn - 1], par)
    shft = np.nonzero(py)[0][0]

    i = 0                                       # start index (first segment)
    while i <= nn - 1:                          # go over all segments
        il = min(i + l - 1, nn - 1)
        k = min(i + n - 1, m + nn - 2)

        lam0 = (sxx[i] + sxx[il]) / 2.
        py = np.roll(response(kind, px, lam0, par), -shft)

        sig = np.zeros(n)
        sig[:il - i + 1] = syy[i:il + 1] - tty  # subtract offset (enhances accuracy)

        if k == m + nn - 2:
            # in last segment, last value of signal padded in between il=nn-1 and il1
            # to ensure roughly correct endpoints
            il1 = min(k, n - m + i)
            sig[il - i + 1:il1 - i + 1] = syy[nn - 1] - tty
        else:
            il1 = il

        cy = dx * np.fft.ifft(np.fft.fft(sig) * np.fft.fft(py))
        cy[:il1 - i + 1] += tty                 # correct for offset

        y[i:k + 1] += cy[:k - i + 1].real       # add overlapping convolved signal
        i = i + l
    y = np.roll(y, -(m // 2))                   # shift back final signal (response not centered)

    # in case, interpolate in 'featureless' overlap regions.
    # There, small oscillations with an amplitude approx 0.002 are created, due to the
    # abrupt change of delta_nu; when the region is featureless, these become visible
    i = l
    while i <= nn - 1:
        iminus = i - m // 2
        iplus = min(i + m // 2, nn - 2)
        seg = y[iminus - 1:iplus + 2]
        if np.max(np.abs(seg - seg.mean())) < 0.005:
            y[iminus:iplus + 1] = np.interp(sxx[iminus:iplus + 1],
                                            [sxx[iminus - 1], sxx[iplus + 1]],
                                            [y[iminus - 1], y[iplus + 1]])
        i = i + l

    return y[:nn]
