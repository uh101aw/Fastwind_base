"""Python version of plifrac_met.pro: plot the ionization fractions of the metals (file METAL_IDL)
versus tau_Ross or m, optionally compared with a second model.
The figure window and the console are used alternately: in the console mode the inputs are made,
with '3' the window mode is started (move or resize the window)."""
import numpy as np
import matplotlib.pyplot as pyplot
import re

# Importiert die erprobten, fokus-sicheren Funktionen direkt aus deinem pldep-Modul
from pldep import move_window, get_user_input


def load_fortran_table(file_path):
    # Regex to catch omitted 'E' (e.g., '1.234+02' -> '1.234E+02')
    exponent_pattern = re.compile(r'(\d)([-+]\d+)')
    
    parsed_matrix = []
    
    with open(file_path, 'r') as f:
        for line in f:
            if not line.strip(): 
                continue  # Skip blank lines
            
            # Pad the line with spaces to safeguard against shorter trailing lines
            line = line.ljust(110)
            
            row = []
            # 1. Parse I4 (Characters 0 to 4)
            row.append(int(line[0:4].strip()))
            
            # 2. Parse 9 columns of (g10.3, 1x)
            # Starts at character index 6 (skipping the 2x space at indices 4 and 5)
            start_idx = 6
            for _ in range(9):
                # Extract exactly 10 characters for the column data
                chunk = line[start_idx : start_idx + 10].strip()
                
                if chunk:
                    # Clean up missing 'E' inside this specific isolated chunk
                    chunk = exponent_pattern.sub(r'\1E\2', chunk)
                    
                    # Convert to float 
                    val=float(chunk)
                else:
                    val = np.nan  # Handle blank data fields safely
                    
                row.append(val)
                
                # Advance 11 characters forward (10 for the G column width + 1 for the 1x space)
                start_idx += 11
                
            parsed_matrix.append(row)
            
    # Convert the clean Python list of lists directly into a NumPy matrix
    return np.array(parsed_matrix)

def plifrac_met(file, dat, comp=None, cmod=None, atom=None, imin=None, imax=None, taur=False, pdf=False):
    """file: directory of the model (with the file METAL_IDL); dat: object from readmod.
    comp: data object of a comparison model (readmod), cmod: its directory (otherwise asked for)
    atom, imin, imax: no input requested (then plotted once); taur=True: x=taur without asking, plotted once
    pdf=True: every plot is also written to the file plot_ifrac_met_<n>.pdf.
    Returns metal[ion, atom, depth] (IDL index order)."""
    linestyles = ['-', ':', '--', '-.', (0, (3, 1, 1, 1, 1, 1)), (0, (8, 3))]     # IDL line styles 0 to 5

    # Fokus-sichere Eingabe für die Achsenwahl
    if taur:
        char = 'taur'
    else:
        while True:
            char = get_user_input('give in x=axis: m or taur:')
            print(f"User entered: {char}")
            if char in ('m', 'taur'):
                break
            print(' Wrong Input')

    if char == 'taur':
        x = dat.taur
        xtit = 'tau_Ross'
    else:
        x = dat.m
        xtit = 'm'
    nd = len(x)

    file = file + '/METAL_IDL'
    metal= load_fortran_table(file)
    metal=metal.reshape(67,30,10)
    metal=metal.transpose(2,1,0)

    pyplot.close('plifrac_met')                        # window of a previous run
    was_interactive = pyplot.isinteractive()
    fig = None
    nplot = 0

    while True:
        while True:
            print(' ')
            print(' give in No. of atom')
            if atom is not None:
                na = atom
                break
            
            inp_na = get_user_input("No. of atom:")
            print(f"User entered: {inp_na}")
            if not inp_na:
                print(' Cancelled or empty input')
                continue
            try:
                na = int(inp_na)
                break
            except ValueError:
                print(' Wrong input')

        while True:
            print(' ')
            print(' give in min, max  ionization stage (astron. convention)')
            if atom is not None:
                break
                
            inp_stages = get_user_input("Min, Max ionization stage:")
            print(f"User entered: {inp_stages}")
            if not inp_stages:
                print(' Cancelled or empty input')
                continue
            try:
                imin, imax = [int(v) for v in inp_stages.replace(',', ' ').split()]
                if imax <= 9:
                    break
            except (ValueError, IndexError):
                pass
            print(' Wrong input')
            
        if atom is not None and imax > 9:
            return metal

        xmin = x[1]

        y = metal[imin, na - 1, :]
        ymin = y.min()

        if comp is not None:                        # (all inputs are made before the window is opened)
            if cmod:
                file1 = cmod
            else:
                while True:
                    print('input comparison model')
                    file1 = get_user_input("Comparison model directory:")
                    print(f"User entered: {file1}")
                    if file1:
                        break
                    print(' Input cannot be empty')

            file1 = file1 + '/METAL_IDL'
            metal1= load_fortran_table(file1)
            metal1=metal1.reshape(67,30,10)
            metal1=metal1.transpose(2,1,0)

            x1 = comp.taur if char == 'taur' else comp.m

        if fig is None or not pyplot.fignum_exists(fig.number):
            pyplot.ion()                               # the window is opened when the inputs are finished
            fig, ax = pyplot.subplots(num='plifrac_met')
        ax.cla()
        ax.loglog(x, y, nonpositive='mask')
        ax.set_title(dat.name)
        ax.set_xlabel(xtit)
        ax.set_ylabel('ioniz. fraction')
        ax.set_xlim(x[nd - 1], xmin)
        ax.set_ylim(ymin, 2)

        lines = 0
        for i in range(imin + 1, imax + 1):
            lines = lines + 1
            if lines > 5:
                lines = 0
            y = metal[i, na - 1, :]
            ax.plot(x, y, color='C0', linestyle=linestyles[lines])

        if comp is not None:
            y = metal1[imin, na - 1, :]
            ax.plot(x1, y, color='purple')

            lines = 0
            for i in range(imin + 1, imax + 1):
                lines = lines + 1
                if lines > 5:
                    lines = 0
                y = metal1[i, na - 1, :]
                ax.plot(x1, y, color='purple', linestyle=linestyles[lines])

        if pdf:
            nplot = nplot + 1
            fig.savefig(f'plot_ifrac_met_{nplot}.pdf')

        if taur:
            pyplot.show()
            if not was_interactive:
                pyplot.ioff()
            return metal

        pyplot.draw()
        pyplot.pause(0.1)

        while True:
            print(' ')
            print(' new plot    = 0 ')
            print(' end         = 2 ')
            print(' move window = 3 ')
            answer = get_user_input("Please enter your choice:")
            print(f"User entered: {answer}")
            if answer == '3':
                if pyplot.fignum_exists(fig.number):
                    move_window(fig)
                continue
            if answer in ('0', '2'):
                break
            print(' Wrong input')

        try:
            ov = int(answer)
        except (ValueError, TypeError):
            ov = 2

        if ov == 2:
#            pyplot.ioff()
            print('Program finished.')
            print('Close the figure window manually.')
            pyplot.sca(ax)
            pyplot.show()
#            if was_interactive:
#                pyplot.ion()
            return metal
