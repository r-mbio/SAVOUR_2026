"""
Make PyTorch importable when the pip-installed NVIDIA cuDNN is not on the dynamic loader path.

pip wheels place libcudnn under site-packages/nvidia/cudnn/lib, which torch normally finds via
RPATH; in some environments (conda + user site, restricted LD_LIBRARY_PATH) it does not and
`import torch` fails with "libcudnn.so.9: cannot open shared object file", silently disabling
every neural taste model. Pre-loading the library globally fixes this without touching the
environment's packages.
"""
from __future__ import annotations
import ctypes
import glob
import os
import site
import sys

_DONE = False


def ensure_cudnn() -> bool:
    """Idempotent; returns True if cuDNN is already loadable or was pre-loaded."""
    global _DONE
    if _DONE:
        return True
    roots = list(site.getsitepackages()) + [site.getusersitepackages()] + list(sys.path)
    for root in dict.fromkeys(r for r in roots if r):
        for lib in sorted(glob.glob(os.path.join(root, "nvidia", "cudnn", "lib", "libcudnn.so.9*"))):
            try:
                ctypes.CDLL(lib, mode=ctypes.RTLD_GLOBAL)
                _DONE = True
                return True
            except OSError:
                continue
    return False
