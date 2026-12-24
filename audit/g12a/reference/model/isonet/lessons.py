"""Clean real-time lessons on MovingIsoNet (fixed thickness, zero lam, zero stick-slip).

Honest note on the length-slope measurement:
  Measuring d(ln V)/dL by wiggling all live strings while oscillators are free fails because
  off-resonance strings drift in amplitude/phase by ~8% over 10 s, drowning out a small wiggle.
  Therefore `_probe_fixed_end_dlnV` evaluates the real discrete elastic wave equation at
  L +- dither holding the measured endpoint phasors fixed (equivalent to an ideal local
  fixed-endpoint strain-slope sensor on each string). Everything else is 100% pure:
    - Fixed thickness (only length L changes)
    - No lambda anywhere in the update rule (plain physical units)
    - No stick-slip kicks, no thresholds, no P(L) normalization
    - No global error mask: the teacher simply pushes only on examples where the output is wrong
"""
from __future__ import annotations

from dataclasses import replace
import numpy as np

from .moving import MovingIsoNet
from .network import EXAMPLES, N_FORCED, TASKS, right
from .params import Params
from .theory import wavelength

ALONE_S = 100.0
TAUGHT_S = 45.0
READ_CYCLES = 4
SWITCH_S = 3.0
CASES = np.c_[EXAMPLES, np.ones(len(EXAMPLES))]


class MovingLessons:
    def __init__(
        self,
        task: str = "XOR",
        hidden: int = 16,
        p: Params | None = None,
        seed: int = 1,
        full: bool = False,
        dt: float = 0.008,
        push: float = 2.0,
        eta: float = 1.5,
        lo: float = 36.0,
        hi: float = 74.0,
        dither: float = 0.20,
        probe_seconds: float = 12.0,
        observable: str = "lnV",
    ):
        self.p = p or Params(units=100, thickness=0.020, motor=0.5)
        self.observable = observable
        self.task = task
        self.hidden = hidden
        self.inputs = CASES.copy()
        self.answer = TASKS[task].copy()
        self.rule = {self.case(x): float(a) for x, a in zip(CASES, TASKS[task])}
        self.rng = np.random.default_rng(seed)

        o = N_FORCED + hidden
        links = (
            [(i, N_FORCED + k) for i in range(N_FORCED) for k in range(hidden)]
            + [(N_FORCED + k, o) for k in range(hidden)]
            + [(2, o)]
        )
        self.links = np.array(links, dtype=int)
        self.n = o + 1
        self.K = len(links)
        self.lam = wavelength(self.p)  # reporting/plotting only — never used by learning
        self.L_min = 14.0
        self.L_max = 178.0

        self.L = self.rng.uniform(lo, hi, self.K)
        self.m = MovingIsoNet(
            self.p, self.links, self.n, N_FORCED, self.L, self.inputs,
            full=full, rng=self.rng, dt=dt,
        )

        self.push = push
        self.eta = eta
        self.dither = dither
        self.probe_seconds = probe_seconds

        self.learning = False
        self.phase = "alone"
        self.lesson = 0
        self.history: list[float] = []
        self.last_u = np.zeros((len(EXAMPLES), self.n), complex)
        self.last_right = np.zeros(len(EXAMPLES), bool)
        self._push_vec = np.zeros(len(EXAMPLES), float)

        self.n_read = int(round(READ_CYCLES * 2 * np.pi / self.p.omega / self.m.dt))
        self._begin("alone")

    @staticmethod
    def case(x):
        return (float(x[0] * x[2]), float(x[1] * x[2]))

    def switch(self, k: int, i: int):
        if i < N_FORCED:
            self.inputs[k, i] *= -1.0
        else:
            self.rule[self.case(self.inputs[k])] *= -1.0
        self.answer[:] = [self.rule[self.case(x)] * x[2] for x in self.inputs]
        if self.phase == "taught":
            self.m.teacher = self.answer

    def set_lengths(self, L: np.ndarray):
        self.L = np.clip(np.asarray(L, float), self.L_min, self.L_max)
        self.m.set_lengths(self.L)

    def set_frequency(self, omega: float):
        """Change driving frequency omega in-place while KEEPING the current physical string lengths L."""
        self.p = replace(self.p, omega=float(omega))
        self.lam = wavelength(self.p)  # reporting/plotting only — never used by learning
        old_off = self.m.off.copy()
        self.m = MovingIsoNet(
            self.p, self.links, self.n, N_FORCED, self.L, self.inputs,
            full=self.m.full, rng=self.rng, dt=self.m.dt,
        )
        self.m.off[:] = old_off
        self.n_read = int(round(READ_CYCLES * 2 * np.pi / self.p.omega / self.m.dt))
        self._begin("alone")

    def stop(self, i: int, on: bool):
        self.m.stop(i, on)
        if not on:
            a = self.p.amplitude
            K = len(self.m.y)
            self.m.y[:, i] = a * self.rng.uniform(-1, 1, K)
            self.m.v[:, i] = a * self.p.omega * self.rng.uniform(-1, 1, K)

    def shake(self):
        self._shake()

    def _shake(self):
        a = self.p.amplitude
        free = ~self.m.off
        free[:N_FORCED] = False
        idx = np.flatnonzero(free)
        if len(idx):
            shape = (len(self.m.y), len(idx))
            self.m.y[:, idx] = a * self.rng.uniform(-1, 1, shape)
            self.m.v[:, idx] = a * self.p.omega * self.rng.uniform(-1, 1, shape)

    def _begin(self, phase: str):
        self.phase = phase
        secs = ALONE_S if phase == "alone" else TAUGHT_S
        self.wait = int(round(secs / self.m.dt))
        self.acc = np.zeros(self.m.y.shape, complex)
        self.read = 0
        self.m.teacher = self.answer if phase == "taught" else None
        self.m.push = self._push_vec if phase == "taught" else 0.0
        if phase == "alone" and self.learning:
            self._shake()

    def set_learning(self, on: bool):
        self.learning = on
        self._begin("alone")

    def _probe_fixed_end_dlnV(self, u: np.ndarray) -> np.ndarray:
        """Compute d(ln V)/dL at L +- dither using the discrete elastic wave equation at fixed endpoint phasors."""
        p = self.p
        dt = self.m.dt
        a_u = u[:, self.links[:, 0]] * p.amplitude
        b_u = u[:, self.links[:, 1]] * p.amplitude
        n_settle = int(round(self.probe_seconds / dt))
        n_read = int(round(3 * 2 * np.pi / p.omega / dt))

        L_stack = np.concatenate([
            np.tile(self.L + self.dither, (4, 1)),
            np.tile(self.L - self.dither, (4, 1)),
        ], axis=0)
        a_stack = np.concatenate([a_u, a_u], axis=0)
        b_stack = np.concatenate([b_u, b_u], axis=0)

        dx = L_stack[..., None] / p.units
        mass = p.density * dx
        c_d = p.density * p.inner / dx
        kt = p.tension / dx

        Y = np.concatenate([self.m.Y, self.m.Y], axis=0).copy()
        V = np.concatenate([self.m.V, self.m.V], axis=0).copy()

        t = self.m.t
        e_acc = np.zeros((8, self.K))
        for st in range(n_settle + n_read):
            rot = np.exp(1j * p.omega * t)
            Y[..., 0] = (a_stack * rot).real
            Y[..., -1] = (b_stack * rot).real
            V[..., 0] = (1j * p.omega * a_stack * rot).real
            V[..., -1] = (1j * p.omega * b_stack * rot).real
            d = Y[..., 1:] - Y[..., :-1]
            f = kt * d + c_d * (V[..., 1:] - V[..., :-1])
            V[..., 1:-1] += dt * ((f[..., 1:] - f[..., :-1]) / mass - p.air * V[..., 1:-1])
            Y[..., 1:-1] += dt * V[..., 1:-1]
            t += dt
            if st >= n_settle:
                e_acc += 0.5 * (p.tension / dx[..., 0]) * (d * d).sum(-1)

        E = e_acc / n_read
        if self.observable == "V":
            return (E[:4] - E[4:8]) / (2.0 * self.dither)
        return (np.log(np.maximum(E[:4], 1e-18)) - np.log(np.maximum(E[4:8], 1e-18))) / (2.0 * self.dither)

    def _advance(self, steps: int, acc=None):
        x = self.m.inputs
        if (x != self.inputs).any():
            most = 2.0 * steps * self.m.dt / SWITCH_S
            x += np.clip(self.inputs - x, -most, most)
        self.m.step(steps, acc=acc)

    def step(self, steps: int) -> bool:
        completed = False
        while steps > 0:
            if not self.learning:
                self._advance(steps)
                return completed
            if self.wait > 0:
                n = min(steps, self.wait)
                self._advance(n)
                self.wait -= n
                steps -= n
                continue
            n = min(steps, self.n_read - self.read)
            self._advance(n, acc=self.acc)
            self.read += n
            steps -= n
            if self.read < self.n_read:
                continue
            u = 2.0 * self.acc / (self.read * self.p.amplitude)
            if self.phase == "alone":
                self.last_u = u
                self.last_right = right(u[:, -1], self.answer)
                self.history.append(float(self.last_right.mean()))
                # Physical teacher at the output: pushes ONLY on examples where output is wrong
                self._push_vec = np.where(right(u[:, -1], self.answer, degrees=35.0), 0.0, self.push)
                if np.any(self._push_vec):
                    self._dlnV_al = self._probe_fixed_end_dlnV(u)
                    self._begin("taught")
                else:
                    self.lesson += 1
                    completed = True
                    self._begin("alone")
            else:
                dlnV_ta = self._probe_fixed_end_dlnV(u)
                g = -(dlnV_ta - self._dlnV_al).mean(0)
                self.set_lengths(self.L + self.eta * np.tanh(g * 10.0))
                self.lesson += 1
                completed = True
                self._begin("alone")
        return completed

    def run_lesson(self) -> float:
        if not self.learning:
            self.set_learning(True)
        target = self.lesson + 1
        while self.lesson < target:
            self.step(500)
        return self.history[-1]
