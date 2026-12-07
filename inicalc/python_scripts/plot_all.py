"""Python version of plot_all.pro: plot the H (upper right), HeI (lower right) and HeII (upper left)
line profiles of one or several models, each in a window of its own."""
import os

import matplotlib.pyplot as pyplot
import tkinter as tk
from matplotlib.backends.backend_pdf import PdfPages

from heiiprof import heiiprof
from heiprof import heiprof
from hprof import hprof
from plot_lines import close_with_return, screen_size


def move_window(fig, x, y):
    """Move the window of the figure to the pixel position (x, y) (Tk and Qt backends only)."""
    root=tk.Tk()
    root.update_idletasks()
    window = getattr(fig.canvas.manager, 'window', None)
    if hasattr(window, 'wm_geometry'):              # Tk
        window.wm_geometry(f'+{x}+{y}')
    elif hasattr(window, 'move'):                   # Qt
        window.move(x, y)
    root.destroy()

def plot_all(models, star, obs=None, ext=None, vrad=0., vsini=0., vmacro=0., resol=0., hcopy=False,
             lamcomp=None, profcomp=None, lamc1=None, profc1=None, screen=0.45):
    """models: directory (or list of directories) of the models; star: name, also of the pdf file.
    obs: observed profile, file with two columns (lamobs, profobs) or 'oplot' (then lamcomp, profcomp)
    hcopy=True: all plots are also written to the file <star>.pdf (one page per plot)
    screen: each window covers at most this fraction of the screen (it should not be more than 0.5,
        since each window gets a quarter of the screen); the windows are put to the corners of the screen
    Pressing Return in one of the windows closes all three figures.
    Other keywords as in hprof, heiprof, heiiprof.
    """
#    pyplot.close('all')
    
    if obs and obs != 'oplot' and not os.path.exists(obs):
        print(obs, ' does not exist')
        return

    kw = dict(ext=ext, obscomp=obs, vrad=vrad, vsini=vsini, vmacro=vmacro, resol=resol, color=True,
              lamcomp=lamcomp, profcomp=profcomp, lamc1=lamc1, profc1=profc1, screen=screen, show=False)
    fig_h = hprof(models, star, fcl=True, **kw)
    fig_hei = heiprof(models, star, **kw)
    fig_heii = heiiprof(models, star, **kw)

    if hcopy:
        if star=='':
            print('input name for pdf-file, without .pdf')
            star1=input()
        else:
            star1=star
        with PdfPages(star1 + '.pdf') as pdf:
            for fig in (fig_h, fig_hei, fig_heii):
                print(fig)
                pdf.savefig(fig)
    size = screen_size()
    if size:
        sw, sh = size
# first number horizontal, 2nd number vertical        
        print(sw,sh)
        move_window(fig_h, sw - fig_h.canvas.get_width_height()[0]-50, 100)          # H: upper right
        move_window(fig_hei, sw - fig_h.canvas.get_width_height()[0]-50, sh // 2)    # HeI: lower right
        move_window(fig_heii, 100, 100)                                                  # HeII: upper left               
#        move_window(fig_h, sw - fig_h.canvas.get_width_height()[0], 0) 
#        move_window(fig_hei, sw - fig_hei.canvas.get_width_height()[0], sh // 2)    


    close_with_return([fig_h, fig_hei, fig_heii])
    print('To close all three figures, press Return in one of the figure windows.')
    pyplot.show()
