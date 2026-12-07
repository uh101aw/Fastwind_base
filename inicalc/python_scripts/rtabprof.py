"""Python version of rtabprof.pro: read two columns and the equivalent width from a table file."""
import numpy as np


def rtabprof(inpfile, nl, ncol, i1, i2):
    """The file has nl lines with ncol columns, followed by the value ew.
    Returns column i1 (x), column i2 (y), and ew (columns are counted from 1)."""
    with open(inpfile) as f:
        values = f.read().split()

    arr = np.array(values[:ncol * nl], dtype=np.float64).reshape((ncol, nl), order='F')
    x = arr[i1 - 1, :]
    y = arr[i2 - 1, :]
    ew = float(values[ncol * nl])
    return x, y, ew
