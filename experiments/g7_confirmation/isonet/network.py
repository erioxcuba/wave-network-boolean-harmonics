"""Isochronous Stuart-Landau oscillator network coupled by single strings of free length L.

Design principles (zero tricks):
- One string per connection, fixed thickness.
- Continuous physical length L > 0 per string (no weight w, no sigmoid, no detents, no lambda
  inside the dynamics or learning rule).
- Isochronous oscillators: du/dt = (motor * (1 - |u|^2) - friction) * u + u @ M
  (amplitude regulation never shifts natural frequency; no artificial oscillator detuning).
- Local contrastive learning from each string's own elastic energy V(L):
      dL/dt ~ - (d(ln V_taught)/dL - d(ln V_alone)/dL)
  Notice: d(ln V)/dL = (1/V) dV/dL is purely internal to each string (it measures how a tiny
  length change affects its own elastic energy, relative to its current energy).
"""
from __future__ import annotations

import numpy as np

from .params import Params
from .theory import elastic_energy_terms, response, wavelength

EXAMPLES = np.array([[1, 1], [1, -1], [-1, 1], [-1, -1]], float)
TASKS = {
    "AND": np.array([1, -1, -1, -1.]),
    "OR": np.array([1, 1, 1, -1.]),
    "NAND": np.array([-1, 1, 1, 1.]),
    "XOR": np.array([-1, 1, 1, -1.]),
}
N_FORCED = 3  # nodes 0, 1 = inputs A, B; node 2 = reference (+1)


class IsoNet:
    def __init__(self, hidden: int = 16, p: Params | None = None,
                 L_min: float = 12.0, L_max: float = 180.0, n_grid: int = 6000):
        self.p = p or Params()
        self.hidden = hidden
        o = N_FORCED + hidden
        links = (
            [(i, N_FORCED + k) for i in range(N_FORCED) for k in range(hidden)]
            + [(N_FORCED + k, o) for k in range(hidden)]
            + [(2, o)]
        )
        self.links = np.array(links, dtype=int)
        self.n = o + 1
        self.K = len(links)

        # Precompute exact wave tables on a plain physical length grid (no lambda used in grid/learning).
        self.lam = wavelength(self.p)  # reporting only
        self.L_min = float(L_min)
        self.L_max = float(L_max)
        self.L_grid = np.linspace(self.L_min, self.L_max, n_grid)
        s, x = response(self.p, self.L_grid)
        self.self_grid = s * self.p.thickness
        self.cross_grid = x * self.p.thickness

        P, R = elastic_energy_terms(self.p, self.L_grid)
        self.P_grid, self.R_grid = P, R
        self.dP_grid = np.gradient(P, self.L_grid)
        self.dR_grid = np.gradient(R.real, self.L_grid) + 1j * np.gradient(R.imag, self.L_grid)

    def _interp_complex(self, L, table):
        return np.interp(L, self.L_grid, table.real) + 1j * np.interp(L, self.L_grid, table.imag)

    def matrix(self, L, mistuned=None):
        """Coupling matrix M for a batch of length vectors L (B, K). Fixed thickness, zero detuning."""
        s = self._interp_complex(L, self.self_grid)
        x = self._interp_complex(L, self.cross_grid)
        M = np.zeros((len(L), self.n, self.n), complex)
        for k, (i, j) in enumerate(self.links):
            M[:, i, i] += s[:, k]
            M[:, j, j] += s[:, k]
            M[:, i, j] += x[:, k]
            M[:, j, i] += x[:, k]
        M = -1j / self.p.omega * M
        if mistuned is not None:
            M[:, np.arange(self.n), np.arange(self.n)] += 1j * mistuned
        return M

    def start(self, B: int, rng: np.random.Generator, inputs=EXAMPLES):
        """Forced inputs and reference at amplitude 1; free oscillators at random phases."""
        inputs = np.asarray(inputs, float)
        u = np.zeros((B, len(inputs), self.n), complex)
        u[..., 2] = 1.0
        u[..., :inputs.shape[1]] = inputs
        u[..., N_FORCED:] = np.exp(2j * np.pi * rng.random(u[..., N_FORCED:].shape)) * 0.9
        return u

    def settle(self, M, u, seconds: float = 160.0, answer=None, push: float = 0.0,
               dt: float = 0.18, tol: float = 0.0):
        """Integrate the isochronous Stuart-Landau envelope equations.

        If tol > 0, stops early once max |du| < tol (wait for dynamical stability).
        """
        p = self.p
        steps = int(round(seconds / dt))
        for step in range(steps):
            r = abs(u) ** 2
            d = u @ M + (p.motor * (1.0 - r) - p.friction) * u
            if answer is not None and np.any(push):
                d[..., -1] += push * (answer - u[..., -1])
            d[..., :N_FORCED] = 0.0
            u = u + 0.5 * dt * d
            if tol > 0.0 and step > 20 and step % 10 == 0:
                if float(np.max(np.abs(d[..., N_FORCED:]))) < tol:
                    break
        return u

    def energy_and_grad(self, u, L, dither: float = 0.0):
        """Return (V, d(ln V)/dL) for each string (B, E, K).

        If dither > 0, computes d(ln V)/dL by a physical two-point length probe
        (ln V(L + dither) - ln V(L - dither)) / (2 * dither) instead of analytic derivatives.
        """
        a, b = u[..., self.links[:, 0]], u[..., self.links[:, 1]]
        sh = abs(a) ** 2 + abs(b) ** 2
        ab = a * b.conj()

        def eval_V(L_eval):
            P = np.interp(L_eval, self.L_grid, self.P_grid)[:, None, :]
            R = self._interp_complex(L_eval, self.R_grid)[:, None, :]
            return P * sh + 2.0 * (R * ab).real

        V = eval_V(L)
        if dither > 0.0:
            Vp = eval_V(np.clip(L + dither, self.L_min, self.L_max))
            Vm = eval_V(np.clip(L - dither, self.L_min, self.L_max))
            dlnV = (np.log(np.maximum(Vp, 1e-18)) - np.log(np.maximum(Vm, 1e-18))) / (2.0 * dither)
            return V, dlnV

        dP = np.interp(L, self.L_grid, self.dP_grid)[:, None, :]
        dR = self._interp_complex(L, self.dR_grid)[:, None, :]
        dV = dP * sh + 2.0 * (dR * ab).real
        return V, dV / (V + 1e-18)


def right(z, answer, degrees: float = 45.0):
    """True when output phasor z is within `degrees` of the target sign (+1 or -1)."""
    return (z * answer).real > np.cos(np.deg2rad(degrees)) * abs(z)
