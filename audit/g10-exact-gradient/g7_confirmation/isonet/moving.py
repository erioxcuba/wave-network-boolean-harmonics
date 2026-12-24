"""Real time-domain 100-elastic moving strings coupled to isochronous oscillators.

Each oscillator regulates its total mechanical energy r^2 = (y^2 + (v/omega)^2) / A^2
symmetrically in (y, v), so its natural frequency stays strictly omega at every amplitude
(zero Van der Pol frequency shift, zero harmonics, zero oscillator retuning).
"""
from __future__ import annotations

import numpy as np

from .params import Params


class MovingIsoNet:
    def __init__(self, p: Params, edges, n_nodes: int, n_forced: int, lengths, inputs,
                 full: bool = False, rng: np.random.Generator | None = None, dt: float = 0.01,
                 thickness=None):
        self.p = p
        self.edges = np.asarray(edges, dtype=int)
        self.n = n_nodes
        self.nf = n_forced
        self.full = full
        self.dt = dt
        self.t = 0.0
        self.inputs = np.asarray(inputs, float)

        K, S, N = len(self.inputs), len(self.edges), p.units
        rng = rng or np.random.default_rng()
        self.y = p.amplitude * rng.uniform(-1, 1, (K, n_nodes))
        self.v = p.amplitude * p.omega * rng.uniform(-1, 1, (K, n_nodes))
        self.Y = np.zeros((K, S, N + 1))
        self.V = np.zeros((K, S, N + 1))
        self.H = np.zeros((K, S, N + 1))
        self.W = np.zeros((K, S, N + 1))
        self.teacher = None
        self.push = 0.0
        self.lengths = None
        self.k0 = np.full(n_nodes, p.omega ** 2)
        self.off = np.zeros(n_nodes, bool)
        self.off_since = np.zeros(n_nodes)
        self.off_from = np.zeros((K, n_nodes), complex)

        self.ia = np.zeros((S, n_nodes))
        self.ib = np.zeros((S, n_nodes))
        self.ia[np.arange(S), self.edges[:, 0]] = 1.0
        self.ib[np.arange(S), self.edges[:, 1]] = 1.0
        self.set_lengths(lengths, thickness=thickness)

    def stop(self, i: int, on: bool = True):
        """Stop oscillator i smoothly (or release it to oscillate again)."""
        if on and not self.off[i]:
            self.off_since[i] = self.t
            self.off_from[:, i] = (self.y[:, i] - 1j * self.v[:, i] / self.p.omega) * np.exp(-1j * self.p.omega * self.t)
        self.off[i] = on

    def _hold_stopped(self):
        o, p = self.off, self.p
        r = np.clip((self.t - self.off_since[o]) / 3.0, 0.0, 1.0)
        u = self.off_from[:, o] * (1.0 - r) * np.exp(1j * p.omega * self.t)
        self.y[:, o], self.v[:, o] = u.real, -p.omega * u.imag

    def set_lengths(self, lengths, thickness=None):
        p = self.p
        L = np.asarray(lengths, float)
        if thickness is None:
            th = np.full(len(L), p.thickness, float)
        else:
            th = np.broadcast_to(np.asarray(thickness, float), len(L)).copy()
        th = np.maximum(th, 1e-6)
        if self.lengths is not None and self.full:
            self.H *= (L / self.lengths)[:, None]
        self.lengths = L
        self.thickness = th
        self.dx = (L / p.units)[:, None]
        self.m = p.density * th[:, None] * self.dx
        self.c = p.density * th[:, None] * p.inner / self.dx
        self.rest = self.dx / p.stretch
        self.k = p.tension * th[:, None] / (self.dx - self.rest)
        self.kt = p.tension * th[:, None] / self.dx

    def forced(self, t: float):
        p = self.p
        ramp = min(1.0, t / 3.0)
        a = ramp * p.amplitude * self.inputs
        return a * np.cos(p.omega * t), -p.omega * a * np.sin(p.omega * t)

    def step(self, steps: int = 1, acc=None, energy_acc=None):
        p, dt, e = self.p, self.dt, self.edges
        Y, V, H, W = self.Y, self.V, self.H, self.W
        inv_a2 = 1.0 / (p.amplitude ** 2)
        inv_w2 = 1.0 / (p.omega ** 2)
        for _ in range(steps):
            y, v = self.y, self.v
            y[:, :self.nf], v[:, :self.nf] = self.forced(self.t)
            if self.off.any():
                self._hold_stopped()
            Y[..., 0], Y[..., -1] = y[:, e[:, 0]], y[:, e[:, 1]]
            V[..., 0], V[..., -1] = v[:, e[:, 0]], v[:, e[:, 1]]

            d = Y[..., 1:] - Y[..., :-1]
            if self.full:
                h = H[..., 1:] - H[..., :-1] + self.dx
                seg = np.sqrt(d * d + h * h)
                g_el = self.k * np.maximum(seg - self.rest, 0.0) / seg
                fh = g_el * h + self.c * (W[..., 1:] - W[..., :-1])
                f = g_el * d + self.c * (V[..., 1:] - V[..., :-1])
                W[..., 1:-1] += dt * ((fh[..., 1:] - fh[..., :-1]) / self.m - p.air * W[..., 1:-1])
                H[..., 1:-1] += dt * W[..., 1:-1]
            else:
                f = self.kt * d + self.c * (V[..., 1:] - V[..., :-1])

            V[..., 1:-1] += dt * ((f[..., 1:] - f[..., :-1]) / self.m - p.air * V[..., 1:-1])
            Y[..., 1:-1] += dt * V[..., 1:-1]

            pull = f[..., 0] @ self.ia - f[..., -1] @ self.ib
            # Isochronous energy-regulated limit cycle: r^2 = (y^2 + (v/omega)^2) / A^2
            r2 = (y * y + v * v * inv_w2) * inv_a2
            gain = 0.5 * (p.motor * (1.0 - r2) - p.friction)
            a = -self.k0 * y + pull + gain * v
            if self.teacher is not None and np.any(self.push):
                a[:, -1] += self.push * (-p.amplitude * p.omega * self.teacher * np.sin(p.omega * self.t) - v[:, -1])

            v_next = v + dt * a
            y_next = y + dt * (v_next + gain * y)
            free = ~self.off
            free[:self.nf] = False
            self.v[:, free] = v_next[:, free]
            self.y[:, free] = y_next[:, free]
            self.t += dt

            if acc is not None:
                acc += self.y * np.exp(-1j * p.omega * self.t)
            if energy_acc is not None:
                # Real instantaneous transverse elastic energy of each string (unit thickness)
                energy_acc += 0.5 * (p.tension / self.dx[:, 0]) * (d * d).sum(-1)

    def run(self, seconds: float):
        self.step(int(round(seconds / self.dt)))

    def phasors(self, cycles: int = 8):
        """Complex amplitude of every oscillator (0 deg = in phase with reference), (K, n)."""
        n = int(round(cycles * 2 * np.pi / self.p.omega / self.dt))
        acc = np.zeros(self.y.shape, complex)
        self.step(n, acc=acc)
        return 2.0 * acc / (n * self.p.amplitude)
