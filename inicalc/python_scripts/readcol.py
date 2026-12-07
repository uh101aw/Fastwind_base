"""Python version of the IDL Astronomy Library routine READCOL."""
import numpy as np

# IDL format letters -> numpy types (None = column is skipped).
# Same widths as in IDL: I = 16 bit integer, L = 32 bit longword, B = byte.
_TYPES = {'A': str, 'B': np.uint8, 'D': np.float64, 'F': np.float32,
          'I': np.int16, 'L': np.int32, 'X': None}


def readcol(name, fmt=None, ncol=None, skipline=0, numline=None, silent=False):
    """Read a free-format ASCII file with columns of data.

    Lines of data not meeting the specified format (e.g. comments, headers)
    are ignored. Columns may be separated by commas or spaces. The number of
    lines in the file need not be known.

    Parameters
    ----------
    name : str
        Name of the ASCII data file.
    fmt : str, optional
        One letter per column: A string, B byte, D double, F float, I integer
        (16 bit), L longword (32 bit), X skip this column. Blanks and
        parentheses are ignored, e.g. 'A,I,F' or '(A, I, F)'.
        Columns without a specified format are read as floating point.
    ncol : int, optional
        Number of columns to be returned (the 'X' columns not counted).
        Needed if no fmt is given; if larger than the number of letters in
        fmt, the remaining columns are read as floating point.
    skipline : int
        Number of lines to skip at the top of the file.
    numline : int, optional
        Number of lines to read (after skipline). Default: whole file.
    silent : bool
        If False, each skipped line and the number of valid lines is printed.

    Returns
    -------
    tuple of numpy arrays, one per column (X columns excluded), with the type
    given by fmt. Numbers are converted to the specified type, e.g. 0.13 read
    with 'I' becomes 0. String columns must not contain spaces or commas.

    Examples
    --------
    >>> name, hr, mn, sec, deg, dmin, dsec = readcol('POSITION', 'A,I,I,F,I,I,F')
    >>> hr, mn, sec = readcol('POSITION', 'X,I,I,F')
    >>> x, y = readcol('table.dat', ncol=2)       # two float columns
    """
    if fmt is None:
        if ncol is None:
            raise ValueError('readcol: give fmt or ncol')
        fmt = ''
        if not silent:
            print('% READCOL: Format keyword not supplied - '
                  'All columns assumed floating point')

    # remove blanks and parentheses, upper case; empty entries mean 'F'
    fmt = ''.join(fmt.split()).replace('(', '').replace(')', '').upper()
    types = [t[:1] or 'F' for t in fmt.split(',')]
    for i, t in enumerate(types):
        if t not in _TYPES:
            raise ValueError(f'Illegal format {t} in field {i}')
    nout = sum(t != 'X' for t in types)
    types += ['F'] * ((ncol or 0) - nout)          # no format given -> floating point
    out = [t for t in types if t != 'X']           # types of the output columns
    ncol = len(out)

    with open(name) as f:
        lines = f.read().splitlines()
    lines = lines[skipline:]
    if numline:
        lines = lines[:numline]

    columns = [[] for t in out]
    for j, line in enumerate(lines):
        row = _split(line, types, ncol)
        if row is None:
            if not silent:
                print(f'% READCOL: Skipping Line {skipline + j + 1}')
            continue
        for column, value in zip(columns, row):
            column.append(value)

    ngood = len(columns[0])
    if ngood == 0:
        raise ValueError('ERROR - No valid lines found for specified format')
    if not silent:
        print(f'% READCOL: {ngood} valid lines read')

    return tuple(np.array(c, dtype=_TYPES[t]) for c, t in zip(columns, out))


def _split(line, types, ncol):
    """Values of one line (X columns dropped), or None if the line is not valid."""
    if len(line) < ncol:                     # need at least 1 character per column
        return None
    fields = line.replace(',', ' ').split()
    fields += [''] * (len(types) - len(fields))   # missing fields are empty
    row = []
    for t, var in zip(types, fields):
        if t == 'A':
            row.append(var)
        elif t != 'X':
            try:                             # valid number? (D exponent allowed)
                row.append(float(var.replace('D', 'E').replace('d', 'e')))
            except ValueError:
                return None
    return row
