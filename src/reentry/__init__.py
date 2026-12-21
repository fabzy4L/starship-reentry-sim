"""Starship belly-first reentry: correlations, trajectory, surrogate field, CFD setup."""
from .atmosphere import atmosphere
from .geometry import Stadium

__all__ = ["atmosphere", "Stadium"]
__version__ = "0.1.0"
