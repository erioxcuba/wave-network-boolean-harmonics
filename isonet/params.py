"""Physical parameters for the isochronous single-string network."""
from __future__ import annotations

from dataclasses import dataclass


@dataclass(frozen=True)
class Params:
    omega: float = 3.0          # rad/s, natural frequency of every oscillator
    motor: float = 0.5          # isochronous limit-cycle gain
    friction: float = 0.05      # linear damping of each oscillator
    amplitude: float = 0.1      # natural amplitude of a free oscillator and forced inputs
    tension: float = 30.65      # tension of a unit-thickness string
    density: float = 0.1        # linear mass density of a unit-thickness string
    stretch: float = 2.4        # straight length / rest length (for full 2D elastics)
    air: float = 0.25           # air drag on the string (1/s)
    inner: float = 25 / 16      # internal Kelvin-Voigt damping of the string
    units: int = 100            # discrete elastic segments per string
    thickness: float = 0.020    # fixed thickness of every string (only length learns)
