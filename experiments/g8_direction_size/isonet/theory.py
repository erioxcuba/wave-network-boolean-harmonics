"""Exact steady-state wave response and elastic energy of a discrete damped string.

Nothing in the learning rule uses wavelengths or target lengths: all length attractors
emerge directly from the elastic energy V(L) of the vibrating string itself.
"""
from __future__ import annotations

import numpy as np

from .params import Params


def wavelength(p: Params) -> float:
    """Reference wavelength (used only for reporting/initialization, never by learning)."""
    return float(2 * np.pi / p.omega * np.sqrt(p.tension / p.density))


def response(p: Params, length):
    """(self_, cross) impedance of unit-thickness strings of given lengths.

    With ends oscillating as y_a e^{iwt}, y_b e^{iwt}, the string pulls on end a with
    self_ * y_a + cross * y_b.
    """
    L = np.atleast_1d(np.asarray(length, float))
    n, w = p.units, p.omega
    dx = L / n
    kappa = p.tension / dx + 1j * w * p.density * p.inner / dx
    z = np.arccos(1 - (w ** 2 - 1j * w * p.air) * p.density * dx / (2 * kappa) + 0j)
    z = np.where(z.imag > 0, -z, z)
    e = lambda x: np.exp(-1j * x * z)
    sn = 1 - e(2 * n)
    return kappa * (e(1) * (1 - e(2 * (n - 1))) / sn - 1), kappa * e(n - 1) * (1 - e(2)) / sn


def elastic_energy_terms(p: Params, length):
    """Time-averaged total elastic energy V(L) (proportional to total extra length) of a string:

        V(L) = P(L) * (|y_a|^2 + |y_b|^2) + 2 Re(R(L) * y_a * conj(y_b))

    for normalized complex amplitudes y_a, y_b (in units of p.amplitude).
    Note: V(L) = (T / 4) * A^2 * sum_j |dU_j|^2 / dx has its exact natural minima at
    L = 1.0 * lambda (in-phase ends) and L = 1.5 * lambda (anti-phase ends) with zero
    hardcoded wavelengths.
    """
    L = np.atleast_1d(np.asarray(length, float))
    n, w = p.units, p.omega
    dx = L / n
    kappa = p.tension / dx + 1j * w * p.density * p.inner / dx
    z = np.arccos(1 - (w ** 2 - 1j * w * p.air) * p.density * dx / (2 * kappa) + 0j)[:, None]
    j = np.arange(n + 1)
    sn = np.sin(z * n)
    a, b = np.sin(z * (n - j)) / sn, np.sin(z * j) / sn
    da, db = np.diff(a, axis=1), np.diff(b, axis=1)
    k = 0.25 * p.tension * p.amplitude ** 2 / dx[:, None]
    return (k * abs(da) ** 2).sum(1), (k * da * db.conj()).sum(1)
