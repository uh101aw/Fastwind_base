"""Helper for the interactive plot routines (pldep, plifrac, plifrac_met)."""
import matplotlib.pyplot as pyplot


def show_now(fig):
    """Draw the figure now, so that it is visible while the console waits for an input."""
    pyplot.show(block=False)
    fig.canvas.draw()
    fig.canvas.flush_events()
