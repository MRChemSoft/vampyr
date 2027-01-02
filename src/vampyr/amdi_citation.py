"""Citation notice for the graph-guided AMDI algorithm.

The notice is stored here (no network access needed) and printed to stderr,
as one block, the first time a Python process actually uses the graph-guided
selection. Later calls in the same process print nothing, so candidate sweeps
and timing repetitions show it once; stdout stays free for numerical and
machine-readable results.

Only the graph-guided selectors call :func:`notify_amdi_use`. Importing the
modules, ``--help``, report regeneration, native crop and the eta=0 norm-only
control stay silent.
"""

import sys
import threading

CITATION_NOTICE = """\
You used the AMDI algorithm. Please cite the following paper:

Christian Tantardini, Stig Rune Jensen, Roberto Di Remigio Eikås, and Joakim Henrik Beck.
State-Dependent Diffusion Operators on Adaptive Multiresolution Trees.
arXiv preprint arXiv:2610.01809 [math.NA] (2026).
URL: https://arxiv.org/abs/2610.01809
DOI: https://doi.org/10.48550/arXiv.2610.01809
Corresponding author: Christian Tantardini <christiantantardini@ymail.com>
"""

_lock = threading.Lock()
_shown = False


def notify_amdi_use(stream=None):
    """Print the citation notice once per process; return True if it was printed by this call."""
    global _shown
    with _lock:
        if _shown:
            return False
        _shown = True
    out = sys.stderr if stream is None else stream
    try:
        out.write(CITATION_NOTICE)
        out.flush()
    except (OSError, ValueError, AttributeError):
        pass  # a closed or missing stderr must never break a computation
    return True
