"""Python version of pldep.pro: plot the departure coefficient of a level versus tau_Ross (or m);
further levels can be overplotted.  The figure window and the console are used alternately:
in the console mode the inputs are made, with '3' the window mode is started (move or resize the window)."""
import matplotlib.pyplot as pyplot
from matplotlib.widgets import Button

def ipyth():
    """Gibt True zurück, wenn der Code in Spyder/IPython läuft, 
    und False, wenn er in der normalen System-Shell läuft."""
    try:
        # Die globale Funktion __IPYTHON__ existiert nur im IPython-Kernel
        __IPYTHON__
        return True
    except NameError:
        return False

def get_user_input(prompt_text="Enter value:"):
    """
    Universelle, saubere Eingabefunktion für Windows und Linux.
    Verhindert doppelte Fenster und behält den Fokus.
    """
    # Sicherheits-Weiche für die native System-Shell (Linux/Windows)
    if not ipyth():
        return input(f"{prompt_text} ")

    # Wenn in IPython (Spyder), ermittle das aktive Matplotlib-Backend
    backend = str(pyplot.get_backend()).lower()
    
    # =================================================================
    # FALL A: Das System läuft mit einem Qt-Backend (QtAgg, PyQt5, etc.)
    # =================================================================
    if "qt" in backend:
        try:
            from PyQt5.QtWidgets import QInputDialog, QLineEdit
        except ImportError:
            try:
                from PyQt6.QtWidgets import QInputDialog, QLineEdit
            except ImportError:
                from PySide6.QtWidgets import QInputDialog, QLineEdit

        # 'None' als Parent verhindert das leere Hintergrundfenster komplett
        value, ok = QInputDialog.getText(
            None, "Input Required", prompt_text, QLineEdit.Normal, ""
        )
        return value if ok else None

    # =================================================================
    # FALL B: Das System läuft mit dem Tk-Backend (TkAgg)
    # =================================================================
    else:
        import tkinter as tk
        from tkinter import simpledialog
        
        # Wir erstellen ein unsichtbares Tkinter-Hauptfenster im Hintergrund
        root = tk.Tk()
        root.withdraw() 
        
        # Zwinge das unsichtbare Hilfsfenster nach ganz oben im OS-Stack
        root.lift()
        root.attributes("-topmost", True)
        
        # Öffne den Standard-Dialog. Da 'root' versteckt ist, sieht man 
        # NUR die kleine Eingabebox. Funktioniert fehlerfrei auf Win/Linux.
        user_input = simpledialog.askstring("Input Required", prompt_text, parent=root)
        
        # Wichtig: Löscht das versteckte Fenster komplett aus dem Speicher
        root.destroy()
        return user_input

#
# --------------------------------------------------
# Move mode
# --------------------------------------------------

def move_window(fig):
    move_finished = False

    button_ax = fig.add_axes([0.75, 0.02, 0.20, 0.06])
    button = Button(button_ax, "End move")

    def end_move(event):
        nonlocal move_finished
        move_finished = True

    button.on_clicked(end_move)

    print()
    print("Move mode active.")
    print("Move or resize the figure window.")
    print("Click 'End move' when finished.")

    while not move_finished and pyplot.fignum_exists(fig.number):
        pyplot.pause(0.1)

    # Disconnect all widget mouse events and remove the axes completely
    button.disconnect_events()
    if pyplot.fignum_exists(fig.number):
        button_ax.remove()
        fig.canvas.draw_idle()

    print("Returned from move mode.")

# --------------------------------------------------
# Main program
# --------------------------------------------------

def pldep(dat, m=False):
    """dat: object from readmod; m=True: x=column density instead of tau_Ross."""
    ov = 0
    n = [str(s).rstrip() for s in dat.levnam]
    linestyles = ['-', ':', '--', '-.', (0, (3, 1, 1, 1, 1, 1)), (0, (8, 3))]     # IDL line styles 0 to 5

    pyplot.close('pldep')                              # window of a previous run
    was_interactive = pyplot.isinteractive()
    fig = None

    while True:
        print(' '.join(n))
        print('')
        print('give in desired level')
        lev = get_user_input("Please enter your input:")
        print(f"User entered: {lev}")

        # Abbruch oder leere Eingabe abfangen
        if not lev:
            print(' Cancelled or empty input!')
            continue

        if lev not in n:
            print(' level not found!!!')
            continue
        i = n.index(lev)
        print(' level no = ', i + 1)

        if m:
            x = dat.m
            xtit = 'column density'
        else:
            x = dat.taur
            xtit = 'tau_Ross'
        nd = len(x)
        xmin = x[1]

        y = dat.dep[i, :]

        window_open = fig is not None and pyplot.fignum_exists(fig.number)
        if not window_open:
            ov = 0                                  # no window (yet, or closed): new plot
        if ov == 0:
            while True:
                print(' ')
                print(' bi, lin = 0, log = 1?')
                q = get_user_input("Please enter your input:")
                print(f"User entered: {q}")

                if q in ('0', '1'):
                    break
                print(' Wrong input')

            if not window_open:                     # the window is opened when the inputs are finished
                pyplot.ion()
                fig, ax = pyplot.subplots(num='pldep')
            ax.cla()
            lines = 0
            if q == '0':
                ax.semilogx(x, y, nonpositive='mask')
            else:
                ax.loglog(x, y, nonpositive='mask')
            ax.set_title(dat.name)
            ax.set_xlabel(xtit)
            ax.set_ylabel('dep. coeff.')
            ax.set_xlim(x[nd - 1], xmin)
            ax.set_ylim(ax.get_ylim())             # y range stays fixed for the overplots (as in IDL)
        else:
            lines = lines + 1
            if lines == 6:
                lines = 0
            ax.plot(x, y, color='C0', linestyle=linestyles[lines])

        pyplot.draw()
        pyplot.pause(0.1)

        while True:
            print(' ')
            print(' new plot    = 0 ')
            print(' overplot    = 1 ')
            print(' end         = 2 ')
            print(' move window = 3 ')

            answer = get_user_input("Please enter your input:")
            print(f"User entered: {answer}")
            
            if answer == '3':
                if pyplot.fignum_exists(fig.number):
                    move_window(fig)
                continue
            if answer in ('0', '1', '2'):
                break
            print(' Wrong input')

        try:
            ov = int(answer)
        except (ValueError, TypeError):
            # Fallback, falls das Fenster geschlossen wurde ohne gültige Zahl
            ov = 2 

        if ov == 2:
 #           pyplot.ioff()
            print('Program finished.')
            print('Close the figure window manually.')
            pyplot.sca(ax)
            pyplot.show()
#            if was_interactive:
#                pyplot.ion()
            return
