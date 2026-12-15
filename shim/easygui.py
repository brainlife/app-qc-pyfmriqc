"""Stand-in for easygui: pyfMRIqc only opens dialogs when run without options.

On brainlife.io pyfMRIqc always gets its options on the command line, so dialogs are never
needed; warnings that pyfMRIqc shows in a message box are printed instead.
"""
import sys


def msgbox(*args, **kwargs):
    print("pyfMRIqc: " + " ".join(str(a) for a in args), file=sys.stderr)


def _no_dialog(*args, **kwargs):
    raise RuntimeError("pyfMRIqc asked for an interactive dialog; pass all options on the command line")


enterbox = fileopenbox = diropenbox = _no_dialog
