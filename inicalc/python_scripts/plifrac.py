"""Python version of plifrac.pro: plot the ionization fractions of an atom versus tau_Ross.
The figure window and the console are used alternately: in the console mode the inputs are made,
with '3' the window mode is started (move or resize the window)."""
import matplotlib.pyplot as pyplot

# Importiert die erprobten, fokus-sicheren Funktionen direkt aus deinem pldep-Modul
from pldep import move_window, get_user_input


def plifrac(dat, pdf=False):
    """dat: object from readmod; pdf=True: every plot is also written to the file plot_ifrac_<n>.pdf."""
    nion, natom = dat.ifrac.shape[:2]
    print(' Number of atoms : ', natom)
    print(' max. no. of ions: ', nion)
    linestyles = ['-', ':', '--', '-.', (0, (3, 1, 1, 1, 1, 1)), (0, (8, 3))]     # IDL line styles 0 to 5

    pyplot.close('plifrac')                            # window of a previous run
    was_interactive = pyplot.isinteractive()
    fig = None
    nplot = 0

    while True:
        while True:
            print(' ')
            print(' give in No. of atom')
            
            # Fokus-sichere Eingabe statt dem blockierenden standardmäßigen input()
            inp_na = get_user_input("No. of atom:")
            print(f"User entered: {inp_na}")
            
            # Abbrechen oder leere Eingabe abfangen
            if not inp_na: 
                print(' Cancelled or empty input')
                continue
                
            try:
                na = int(inp_na)
                if 1 <= na <= natom:
                    break
            except ValueError:
                pass
            print(' Wrong input')
            
        while True:
            print(' ')
            print(' give in min, max  ionization stage (astron. convention)')
            
            # Fokus-sichere Eingabe für die Ionisationsstufen
            inp_stages = get_user_input("Min, Max ionization stage:")
            print(f"User entered: {inp_stages}")
            
            if not inp_stages:
                print(' Cancelled or empty input')
                continue
                
            try:
                imin, imax = [int(v) for v in inp_stages.replace(',', ' ').split()]
                if imin >= 1 and imax <= nion:
                    break
            except (ValueError, IndexError):
                pass
            print(' Wrong input')

        x = dat.taur
        nd = len(x)
        xmin = x[1]

        y = dat.ifrac[imin - 1, na - 1, :]
        ymin = y.min()

        if fig is None or not pyplot.fignum_exists(fig.number):
            pyplot.ion()                               # the window is opened when the inputs are finished
            fig, ax = pyplot.subplots(num='plifrac')
        ax.cla()
        ax.loglog(x, y, nonpositive='mask')
        ax.set_title(dat.name)
        ax.set_xlabel('tau_Ross')
        ax.set_ylabel('ioniz. fraction')
        ax.set_xlim(x[nd - 1], xmin)
        ax.set_ylim(ymin, 2)

        lines = 0
        for i in range(imin, imax):
            lines = lines + 1
            if lines > 5:
                lines = 0
            y = dat.ifrac[i, na - 1, :]
            ax.plot(x, y, color='C0', linestyle=linestyles[lines])

        if pdf:
            nplot = nplot + 1
            fig.savefig(f'plot_ifrac_{nplot}.pdf')

        pyplot.draw()
        pyplot.pause(0.1)

        while True:
            print(' ')
            print(' new plot    = 0 ')
            print(' end         = 2 ')
            print(' move window = 3 ')
            
            # Fokus-sichere Abfrage für den Menü-Modus am Ende des Plots
            answer = get_user_input("Please enter your choice:")
            print(f"User entered: {answer}")
            
            if answer == '3':
                if pyplot.fignum_exists(fig.number):
                    move_window(fig)
                continue
            if answer in ('0', '2'):
                break

        if answer == '2':
#            pyplot.ioff()
            print('Program finished.')
            print('Close the figure window manually.')
            pyplot.sca(ax)
            pyplot.show()
#            if was_interactive:
#                pyplot.ion()
            return
