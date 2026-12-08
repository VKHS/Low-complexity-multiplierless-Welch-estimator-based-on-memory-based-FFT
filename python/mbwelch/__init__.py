"""Low-complexity multiplierless Welch estimator based on a memory-based FFT: bit-accurate and
cycle-accurate models, references, experiments and code generation."""
from . import ccssi, config, estimator, fft64, fixedpoint, merge, reference, window  # noqa: F401
from .config import Config  # noqa: F401

__all__ = ["ccssi", "config", "estimator", "fft64", "fixedpoint", "merge", "reference", "window", "Config"]
__version__ = "1.0.0"
