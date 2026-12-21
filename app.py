"""Interactive live network viewer, learner, and tester for wave-coupled oscillators.

Shows all 4 examples in a 2x2 grid with the actual physical architecture moving live:
  - Left:   inputs A, B, and reference (R) oscillating up and down
  - Middle: hidden oscillators (1 layer, configurable count)
  - Right:  output oscillator with live phase angle
  - Lines:  every vibrating string drawn oscillator-to-oscillator, colored by wave sign
            (orange = in-phase harmonic 1.0λ, 2.0λ; blue = opposite 0.5λ, 1.5λ, 2.5λ;
            grey = off-resonance), width proportional to thickness.

Click any oscillator on the diagram to interact:
  - Input A, B, or reference (R): flip its phase smoothly in that example
  - Output: flip the expected answer for that truth-table case
  - Hidden oscillator: stop (black) or resume it across all 4 examples

Run:
    python app.py   (Space = pause)
"""
from __future__ import annotations

import sys
import time
import numpy as np
import pyqtgraph as pg
from PySide6 import QtCore, QtGui, QtWidgets
from PySide6.QtCore import Qt

from isonet import EXAMPLES, TASKS, IsoNet, MovingLessons, Params, right, score, train

CANVAS, BACK, PANEL, EDGE, TEXT, SOFT, ACCENT = (
    "#15171c", "#1b1e24", "#21252c", "#353b45", "#d5d9e0", "#8f97a4", "#5b6ee1",
)
ORANGE_HEX, BLUE_HEX, GREEN_HEX, RED_HEX, YELLOW_HEX = (
    "#ffb040", "#4696ff", "#6fd08c", "#ff6b6b", "#ffd54a",
)
UP = np.array([255, 176, 64], float)
DOWN = np.array([70, 150, 255], float)
GREY = np.array([92, 96, 106], float)

pg.setConfigOptions(antialias=True, background=CANVAS, foreground="#c8ccd4")

SETTLE_TEST = 120.0   # s of simulation time after a shake before recording the test result
SURE_STREAK = 5       # consecutive 4/4 lessons in Fast mode = learnt
FAST_LIMIT = 150      # max lessons in Fast mode
NEAR_PX = 18          # click radius in pixels around an oscillator
VALID_DEG = 45.0      # output phase must be within +/-45 deg of 0 deg (Yes) or 180 deg (No)
VALID_AMP = 0.15      # output amplitude |u| must exceed 0.15 (15% of normal height)

STYLE = f"""
QGroupBox {{ border: 1px solid {EDGE}; border-radius: 6px; margin-top: 10px; padding-top: 12px; font-weight: 600; }}
QGroupBox::title {{ subcontrol-origin: margin; left: 10px; padding: 0 4px; color: {SOFT}; }}
QPushButton {{ background: #2d323b; border: 1px solid {EDGE}; border-radius: 5px; padding: 6px 12px; color: {TEXT}; }}
QPushButton:hover {{ background: #363c47; }}
QPushButton:pressed {{ background: #252931; }}
QPushButton:disabled {{ color: #666d79; background: #242830; }}
QPushButton#primary {{ background: {ACCENT}; border-color: {ACCENT}; color: white; font-weight: 600; padding: 8px 12px; }}
QPushButton#primary:hover {{ background: #6d7fee; }}
QPushButton#primary:pressed {{ background: #4c5dc7; }}
QPushButton#mode {{ padding: 6px 6px; border-radius: 4px; background: #262a33; border: 1px solid {EDGE}; color: #c8ccd4; }}
QPushButton#mode:hover {{ background: #313744; }}
QPushButton#mode:checked {{ background: #454d5c; border: 1.5px solid {ACCENT}; color: white; font-weight: 600; }}
QPushButton#mode:disabled {{ color: #666d79; }}
QPushButton#mode:checked:disabled {{ background: #343b48; color: #a3abb8; border-color: #4a5588; }}
QCheckBox {{ spacing: 8px; }}
QCheckBox::indicator {{ width: 15px; height: 15px; border: 1.5px solid #5b6474; border-radius: 3px; background: {PANEL}; }}
QCheckBox::indicator:checked {{ background: {ACCENT}; border-color: #7c8cf0; }}
QLabel#next {{ background: #2a2718; color: #ffe6a0; border-left: 3px solid {YELLOW_HEX}; padding: 8px 12px; font-size: 10pt; border-radius: 3px; }}
QComboBox, QSpinBox {{ background: #262a33; border: 1px solid {EDGE}; border-radius: 4px; padding: 4px 8px; }}
QStatusBar {{ background: {PANEL}; border-top: 1px solid {EDGE}; color: {SOFT}; }}
"""


def apply_theme(app: QtWidgets.QApplication):
    app.setStyle("Fusion")
    app.setFont(QtGui.QFont("Segoe UI", 9))
    pal, R = QtGui.QPalette(), QtGui.QPalette
    for role, color in (
        (R.Window, BACK),
        (R.WindowText, TEXT),
        (R.Base, "#262a33"),
        (R.AlternateBase, PANEL),
        (R.Text, TEXT),
        (R.Button, "#2d323b"),
        (R.ButtonText, TEXT),
        (R.Highlight, ACCENT),
        (R.HighlightedText, "#ffffff"),
    ):
        pal.setColor(role, QtGui.QColor(color))
    app.setPalette(pal)
    app.setStyleSheet(STYLE)


def phase_color(u: complex) -> QtGui.QColor:
    """Orange = in phase with reference (yes, 0 deg), blue = opposite (no, 180 deg), grey when near 90 deg or weak."""
    mag = abs(u)
    c = float(np.cos(np.angle(u))) if mag > 1e-9 else 0.0
    strength = (abs(c) ** 1.5) * min(1.0, mag / (2.0 * VALID_AMP))
    rgb = GREY + strength * ((UP if c > 0 else DOWN) - GREY)
    return QtGui.QColor(*rgb.astype(int))


def string_color(waves: float) -> QtGui.QColor:
    """Color a string by its physical phase push: orange near 1λ,2λ; blue near 0.5λ,1.5λ,2.5λ; grey near 1.25λ."""
    c = float(np.cos(2.0 * np.pi * waves))
    rgb = GREY + abs(c) ** 1.4 * ((UP if c > 0 else DOWN) - GREY)
    return QtGui.QColor(*rgb.astype(int))


def yes_no(v: float) -> str:
    return f"<b style='color:{ORANGE_HEX if v > 0 else BLUE_HEX}'>{'Yes' if v > 0 else 'No'}</b>"


class FastWorker(QtCore.QThread):
    """Runs MovingLessons in a background thread without drawing until learnt or stopped."""
    tick = QtCore.Signal()

    def __init__(self, lessons: MovingLessons):
        super().__init__()
        self.lessons = lessons
        self.stop_flag = False
        self.paused = False
        self.learnt = False
        self.start_len = len(lessons.history)

    @property
    def results(self):
        return self.lessons.history[self.start_len:]

    def run(self):
        self.lessons.set_learning(True)
        while not self.stop_flag:
            if self.paused:
                self.msleep(40)
                continue
            before = len(self.lessons.history)
            self.lessons.step(400)
            if len(self.lessons.history) > before:
                self.tick.emit()
                h = self.results
                if len(h) >= SURE_STREAK and min(h[-SURE_STREAK:]) == 1.0:
                    self.learnt = True
                    return
                if len(h) >= FAST_LIMIT:
                    return


class CalcWorker(QtCore.QThread):
    """Fast envelope training (IsoNet, pure length-only), loaded directly onto MovingIsoNet."""
    progress = QtCore.Signal(object, object)

    def __init__(self, task: str, hidden: int, L0: np.ndarray, seed: int, p: Params, observable: str = "lnV"):
        super().__init__()
        self.args = (task, hidden, L0.copy(), seed, p, observable)
        self.stop_flag = False

    def run(self):
        task, hidden, L0, seed, p, observable = self.args
        net = IsoNet(hidden=hidden, p=p)
        rng = np.random.default_rng(seed)
        curve = []

        def on_step(it, L, _):
            if self.stop_flag:
                return False
            if (it + 1) % 15 == 0:
                sc = float(score(net, task, L, starts=4)[0])
                curve.append((it + 1, sc))
                self.progress.emit(L[0].copy(), list(curve))
                if sc >= 0.99 and it >= 240:
                    return False
            return True

        train(net, task, L0[None], steps=500, rng=rng, dither=0.10, progress=on_step, observable=observable)


class Waiting(QtWidgets.QWidget):
    """Shown instead of the moving strings during Fast learning: a clock, progress ring, then result buttons."""
    remove = QtCore.Signal()
    more = QtCore.Signal()

    def __init__(self):
        super().__init__()
        self.state = "wait"
        self.title = ""
        self.text = ""
        self.part = 0.0
        self.seconds = 0.0

        self.b_remove = QtWidgets.QPushButton("Remove the teacher", self)
        self.b_more = QtWidgets.QPushButton("More lessons", self)
        self.b_remove.setObjectName("primary")
        self.b_remove.clicked.connect(self.remove)
        self.b_more.clicked.connect(self.more)
        for b in (self.b_remove, self.b_more):
            b.setMinimumHeight(42)
            b.setStyleSheet("font-size: 12pt; padding: 4px 20px;")

        v = QtWidgets.QVBoxLayout(self)
        row = QtWidgets.QHBoxLayout()
        row.addStretch(1)
        row.addWidget(self.b_remove)
        row.addWidget(self.b_more)
        row.addStretch(1)
        v.addStretch(1)
        v.addLayout(row)
        v.addSpacing(44)

    def show_state(self, state: str, title: str, text: str, part: float = 0.0, seconds: float = 0.0):
        self.state, self.title, self.text = state, title, text
        self.part, self.seconds = float(np.clip(part, 0.0, 1.0)), float(seconds)
        self.b_remove.setVisible(state in ("ready", "failed"))
        self.b_more.setVisible(state == "failed")
        self.update()

    def paintEvent(self, _):
        q = QtGui.QPainter(self)
        q.setRenderHint(QtGui.QPainter.Antialiasing)
        q.fillRect(self.rect(), QtGui.QColor(CANVAS))
        w, h = self.width(), self.height()
        R = max(30.0, min(w, h) * 0.15)
        c = QtCore.QPointF(w / 2.0, h * 0.34)
        col = QtGui.QColor({"ready": GREEN_HEX, "failed": RED_HEX}.get(self.state, YELLOW_HEX))
        pen = lambda color, width: QtGui.QPen(QtGui.QColor(color), width, Qt.SolidLine, Qt.RoundCap, Qt.RoundJoin)
        at = lambda x, y: c + QtCore.QPointF(x * R, y * R)
        ring = QtCore.QRectF(c.x() - 1.22 * R, c.y() - 1.22 * R, 2.44 * R, 2.44 * R)

        if self.state in ("wait", "paused"):
            q.setPen(pen("#3a3f49", 6))
            q.drawEllipse(ring)
            q.setPen(pen(GREEN_HEX, 6))
            q.drawArc(ring, 90 * 16, -int(360 * 16 * self.part))
            q.setPen(pen(col, 4))
            q.drawEllipse(c, R, R)
            for k in range(12):
                a = k * np.pi / 6.0
                q.drawLine(at(0.86 * np.sin(a), -0.86 * np.cos(a)), at(0.94 * np.sin(a), -0.94 * np.cos(a)))
            for turn, size, width in ((2.0, 0.75, 4), (24.0, 0.50, 7)):
                a = 2.0 * np.pi * self.seconds / turn
                q.setPen(pen(col, width))
                q.drawLine(c, at(size * np.sin(a), -size * np.cos(a)))
        else:
            q.setPen(pen(col, 6))
            q.drawEllipse(c, R, R)
            q.setPen(pen(col, 11))
            if self.state == "ready":
                q.drawPolyline(QtGui.QPolygonF([at(-0.42, 0.02), at(-0.10, 0.36), at(0.46, -0.32)]))
            else:
                q.drawLine(at(-0.34, -0.34), at(0.34, 0.34))
                q.drawLine(at(0.34, -0.34), at(-0.34, 0.34))

        font = q.font()
        font.setPointSize(22)
        font.setBold(True)
        q.setFont(font)
        q.setPen(col)
        top = c.y() + 1.22 * R + 18
        q.drawText(QtCore.QRectF(10, top, w - 20, 42), Qt.AlignCenter, self.title)
        font.setPointSize(11)
        font.setBold(False)
        q.setFont(font)
        q.setPen(QtGui.QColor("#c8ccd4"))
        q.drawText(QtCore.QRectF(20, top + 46, w - 40, 120), Qt.AlignHCenter | Qt.AlignTop | Qt.TextWordWrap, self.text)


class Drawing(pg.GraphicsLayoutWidget):
    """2x2 grid of the 4 examples showing every oscillator and vibrating string live."""
    STRIP = 24
    clicked = QtCore.Signal(int, int)   # (example k, oscillator index i)

    def __init__(self):
        super().__init__()
        self.plots: list[pg.PlotItem] = []
        self.expected: list[QtWidgets.QGraphicsTextItem] = []
        self.pos: np.ndarray | None = None
        self.base: np.ndarray | None = None
        self.items = []
        self.labels = []
        self.shown_in = [None] * 4
        self.shown_ans = [None] * 4
        self.reach = 0.0

        self.scene().sigMouseClicked.connect(self._click)
        self.scene().sigMouseMoved.connect(self._hover)

        self.teacher_banner = self.addLabel(
            "TEACHER holding the output", 0, 0, colspan=2, color=YELLOW_HEX, size="10pt", bold=True,
        )
        self.ci.layout.setRowFixedHeight(0, 22)
        for k in range(4):
            p = self.addPlot(1 + k // 2, k % 2)
            p.hideAxis("left")
            p.hideAxis("bottom")
            p.setMouseEnabled(False, False)
            p.hideButtons()
            p.setMenuEnabled(False)
            p.layout.setRowFixedHeight(0, self.STRIP)
            t = QtWidgets.QGraphicsTextItem(p)
            t.setFont(QtGui.QFont("Segoe UI", 10))
            t.setPos(6, 0)
            self.expected.append(t)
            self.plots.append(p)

    def _under(self, at):
        if self.pos is None:
            return None
        for k, p in enumerate(self.plots):
            if not p.vb.sceneBoundingRect().contains(at):
                continue
            v, px = p.vb.mapSceneToView(at), p.vb.viewPixelSize()
            away = np.hypot(
                (self.pos[:, 0] - v.x()) / max(px[0], 1e-9),
                np.maximum(np.abs(self.pos[:, 1] - v.y()) - self.reach, 0.0) / max(px[1], 1e-9),
            )
            i = int(away.argmin())
            return (k, i) if away[i] < NEAR_PX else None
        return None

    def _click(self, e):
        hit = self._under(e.scenePos()) if e.button() == Qt.LeftButton else None
        if hit is not None:
            e.accept()
            self.clicked.emit(*hit)

    def _hover(self, at):
        v = self.viewport()
        v.setCursor(Qt.PointingHandCursor) if self._under(at) is not None else v.unsetCursor()

    def build(self, ml: MovingLessons):
        n, h = ml.n, ml.hidden
        x, y = np.zeros(n), np.zeros(n)
        y[:3] = [2.2, 0.0, -2.2]  # A (in 1), B (in 2), reference (R)
        if h:
            x[3:3 + h] = 4.5
            y[3:3 + h] = np.linspace(2.6, -2.6, h) if h > 1 else [0.5]
        x[-1], y[-1] = (9.0 if h else 6.0), 0.0
        self.pos = np.c_[x, y]

        e = ml.links
        a, b = self.pos[e[:, 0]], self.pos[e[:, 1]]
        d = b - a
        s = np.linspace(0.0, 1.0, ml.p.units + 1)
        self.base = a[:, None] + d[:, None] * s[None, :, None]  # (K, units+1, 2)

        self.items, self.labels = [], []
        self.shown_in, self.shown_ans = [None] * 4, [None] * 4
        dot_size = 16 if h <= 8 else 11 if h <= 16 else 9

        for k, p in enumerate(self.plots):
            p.clear()
            curves = [p.plot(pen=pg.mkPen("#888", width=1.0)) for _ in range(ml.K)]
            dots = pg.ScatterPlotItem(size=dot_size, pen=pg.mkPen("#e8eaee", width=1))
            p.addItem(dots)

            lbls = []
            for i in range(3):
                w = pg.TextItem(anchor=(1, 0.5))
                w.setPos(self.pos[i, 0] - 0.35, self.pos[i, 1])
                p.addItem(w)
                lbls.append(w)
            self.labels.append(lbls)

            # Subtle layer header labels on the top-left plot
            if k == 0 and h:
                hdr = pg.TextItem(
                    html=f"<span style='color:{SOFT}; font-size:8pt'>{h} hidden (1 layer)</span>",
                    anchor=(0.5, 0),
                )
                hdr.setPos(4.5, 3.15)
                p.addItem(hdr)

            says = pg.TextItem(anchor=(0, 0.5))
            says.setPos(self.pos[-1, 0] + 0.35, self.pos[-1, 1])
            p.addItem(says)

            p.setXRange(-2.1, x.max() + 2.4)
            p.setYRange(-3.2, 3.3)
            self.items.append((curves, dots, says))

    def refresh(self, ml: MovingLessons, zoom: float):
        m = ml.m
        scale = 0.40 / ml.p.amplitude * zoom
        self.reach = 0.40 * zoom
        taught = ml.learning and ml.phase == "taught"
        self.teacher_banner.setOpacity(1.0 if taught else 0.0)

        # Instantaneous phasors for all oscillators (smooth real-time coloring)
        rot = np.exp(-1j * ml.p.omega * m.t)
        u_all = (m.y - 1j * m.v / ml.p.omega) * rot / ml.p.amplitude  # (4, n)

        waves = ml.L / ml.lam
        pens = [pg.mkPen(string_color(w), width=1.4) for w in waves]

        for k, (curves, dots, says) in enumerate(self.items):
            for j, c in enumerate(curves):
                c.setData(self.base[j, :, 0], self.base[j, :, 1] + scale * m.Y[k, j])
                c.setPen(pens[j])

            brushes = [
                QtGui.QColor("#000000") if off else phase_color(u)
                for u, off in zip(u_all[k], m.off)
            ]
            dots.setData(self.pos[:, 0], self.pos[:, 1] + scale * m.y[k], brush=brushes)

            inp = tuple(ml.inputs[k])
            if self.shown_in[k] != inp:
                self.shown_in[k] = inp
                ref_sub = "" if inp[2] > 0 else f"<br><b style='color:{BLUE_HEX}'>180°</b>"
                htmls = (
                    f"<span style='color:{SOFT}'>A</span> {yes_no(inp[0])}",
                    f"<span style='color:{SOFT}'>B</span> {yes_no(inp[1])}",
                    f"<div style='text-align:right'><span style='color:{SOFT}'>ref (R)</span>{ref_sub}</div>",
                )
                for t_item, html in zip(self.labels[k], htmls):
                    t_item.setHtml(html)

            ans = ml.answer[k]
            if self.shown_ans[k] != ans:
                self.shown_ans[k] = ans
                self.expected[k].setHtml(f"<span style='color:#c8ccd4'>expected</span> {yes_no(ans)}")

            z = u_all[k, -1]
            mag = float(abs(z))
            deg = float(np.degrees(np.angle(z)))
            strong = mag > VALID_AMP
            ok = bool(right(z, ans, degrees=VALID_DEG)) and strong
            col = YELLOW_HEX if taught else (GREEN_HEX if ok else RED_HEX)
            amp_col = YELLOW_HEX if taught else (SOFT if strong else RED_HEX)
            amp_tag = f"amp {mag:.2f}" if strong else f"weak {mag:.2f}"
            says.setHtml(
                f"<div style='line-height:1.05'>"
                f"<b style='color:{col}'>{deg:.0f}°</b><br>"
                f"<span style='color:{amp_col}; font-size:8pt'>{amp_tag}</span>"
                f"</div>"
            )


class LengthHistPanel(QtWidgets.QWidget):
    """Live histogram of string lengths L / lambda showing spontaneous harmonic clustering."""

    def __init__(self, lessons: MovingLessons):
        super().__init__()
        self.lessons = lessons
        self.setFixedHeight(190)

    def paintEvent(self, _):
        p = QtGui.QPainter(self)
        p.setRenderHint(QtGui.QPainter.Antialiasing)
        p.fillRect(self.rect(), QtGui.QColor(CANVAS))
        ml = self.lessons
        W, H = self.width(), self.height()
        ml_x, mr_x, mt_y, mb_y = 38, 14, 28, 26
        pw, ph = max(10, W - ml_x - mr_x), max(10, H - mt_y - mb_y)

        w = ml.L / ml.lam
        dist = float(np.abs(w - np.round(2 * w) / 2).mean())
        p.setPen(QtGui.QColor(TEXT))
        p.setFont(QtGui.QFont("Segoe UI", 9, QtGui.QFont.Bold))
        p.drawText(
            ml_x, 18,
            f"string lengths (L / λ)   |   ω = {ml.p.omega:.2f} (λ = {ml.lam:.1f})   |   dist: {dist:.4f}λ",
        )

        lo, hi = 0.5, 3.0
        bins = np.linspace(lo, hi, 51)
        counts, _ = np.histogram(w, bins=bins)
        cmax = max(int(counts.max()), 8)

        for m in (0.5, 1.0, 1.5, 2.0, 2.5, 3.0):
            x = ml_x + (m - lo) / (hi - lo) * pw
            is_pos = int(round(2 * m)) % 2 == 0
            p.setPen(QtGui.QPen(QtGui.QColor(ORANGE_HEX if is_pos else BLUE_HEX), 1, Qt.DotLine))
            p.drawLine(QtCore.QPointF(x, mt_y), QtCore.QPointF(x, mt_y + ph))
            p.setPen(QtGui.QColor(SOFT))
            p.setFont(QtGui.QFont("Consolas", 8))
            p.drawText(QtCore.QRectF(x - 18, mt_y + ph + 4, 36, 16), Qt.AlignCenter, f"{m:.1f}λ")

        bw = pw / (len(bins) - 1)
        for i, cnt in enumerate(counts):
            if cnt == 0:
                continue
            center = 0.5 * (bins[i] + bins[i + 1])
            bh = (cnt / cmax) * ph
            bx = ml_x + i * bw
            by = mt_y + ph - bh
            p.fillRect(QtCore.QRectF(bx + 1, by, max(1.0, bw - 2), bh), string_color(center))


class MainWindow(QtWidgets.QMainWindow):
    def __init__(self):
        super().__init__()
        self.setWindowTitle("Wave-Coupled Oscillator Network — Live Viewer & Learner")
        self.resize(1460, 880)

        self.playing = True
        self.last_wall = time.perf_counter()
        self.fast_clock = 0.0
        self.fast_worker: FastWorker | None = None
        self.calc_worker: CalcWorker | None = None
        self.taught = False
        self.shaken_t: float | None = None
        self.tested_t: float | None = None
        self.tests: list[int] = []
        self.calc_curve: list[tuple[int, float]] = []
        self.show_calc = False

        self.lessons = self._make_lessons("XOR", hidden=16, seed=1)

        central = QtWidgets.QWidget()
        self.setCentralWidget(central)
        root = QtWidgets.QHBoxLayout(central)
        root.setContentsMargins(8, 8, 8, 8)
        root.setSpacing(10)

        # Left visual area (Next bar -> stacked Drawing/Waiting -> lengths + curve)
        left = QtWidgets.QVBoxLayout()
        left.setSpacing(8)
        self.lbl_next = QtWidgets.QLabel()
        self.lbl_next.setObjectName("next")
        self.lbl_next.setWordWrap(True)
        left.addWidget(self.lbl_next)

        self.drawing = Drawing()
        self.drawing.clicked.connect(self._on_click)
        self.drawing.build(self.lessons)
        self.waiting = Waiting()
        self.waiting.remove.connect(self._remove_teacher_from_waiting)
        self.waiting.more.connect(self._start_fast)
        self.canvas = QtWidgets.QStackedWidget()
        self.canvas.addWidget(self.drawing)
        self.canvas.addWidget(self.waiting)
        left.addWidget(self.canvas, stretch=1)

        bottom = QtWidgets.QHBoxLayout()
        bottom.setSpacing(8)
        self.hist_panel = LengthHistPanel(self.lessons)
        self.curve_plot = pg.PlotWidget(title="right answers (%)")
        self.curve_plot.setFixedHeight(190)
        self.curve_plot.setYRange(0, 105)
        self.curve_plot.setLimits(xMin=0, minXRange=10)
        self.curve_plot.getAxis("left").setWidth(38)
        self.curve_plot.setMouseEnabled(False, False)
        self.curve_plot.hideButtons()
        self.curve_line = self.curve_plot.plot(pen=pg.mkPen(GREEN_HEX, width=2), symbol="o", symbolSize=4)
        bottom.addWidget(self.hist_panel, stretch=1)
        bottom.addWidget(self.curve_plot, stretch=1)
        left.addLayout(bottom)
        root.addLayout(left, stretch=1)

        # Right control panel
        panel = QtWidgets.QWidget()
        panel.setFixedWidth(306)
        pv = QtWidgets.QVBoxLayout(panel)
        pv.setSpacing(10)

        # --- Network group
        g_net = QtWidgets.QGroupBox("Network")
        fn = QtWidgets.QFormLayout(g_net)
        self.cmb_task = QtWidgets.QComboBox()
        self.cmb_task.addItems(list(TASKS.keys()))
        self.cmb_task.setCurrentText("XOR")
        fn.addRow("Task:", self.cmb_task)

        self.spn_hidden = QtWidgets.QSpinBox()
        self.spn_hidden.setRange(0, 24)
        self.spn_hidden.setValue(16)
        self.spn_hidden.setToolTip("Hidden oscillators in 1 middle layer (XOR works best around 12–16)")
        fn.addRow("Hidden:", self.spn_hidden)

        self.spn_seed = QtWidgets.QSpinBox()
        self.spn_seed.setRange(1, 999)
        self.spn_seed.setValue(1)
        fn.addRow("Seed:", self.spn_seed)

        freq_row = QtWidgets.QHBoxLayout()
        freq_row.setSpacing(4)
        self.freq_group = QtWidgets.QButtonGroup(self)
        self.freq_group.setExclusive(True)
        self.freq_values = (2.25, 3.00, 3.75)
        self.freq_buttons: list[QtWidgets.QPushButton] = []
        for idx, om in enumerate(self.freq_values):
            b = QtWidgets.QPushButton(f"{om:.2f}")
            b.setObjectName("mode")
            b.setCheckable(True)
            b.setToolTip(f"Jump driving frequency to ω = {om:.2f} while KEEPING current string lengths L")
            self.freq_group.addButton(b, idx)
            freq_row.addWidget(b)
            self.freq_buttons.append(b)
        self.freq_buttons[1].setChecked(True)
        self.freq_group.idClicked.connect(self._on_freq_jump)
        fn.addRow("Freq ω:", freq_row)

        row_rp = QtWidgets.QHBoxLayout()
        self.btn_reset = QtWidgets.QPushButton("Reset")
        self.btn_reset.clicked.connect(self._reset)
        self.btn_pause = QtWidgets.QPushButton("Pause")
        self.btn_pause.clicked.connect(self._toggle_pause)
        self.btn_help = QtWidgets.QPushButton("Help")
        self.btn_help.setToolTip("Open quick usage guide for this interactive viewer")
        self.btn_help.clicked.connect(self._show_help)
        row_rp.addWidget(self.btn_reset)
        row_rp.addWidget(self.btn_pause)
        row_rp.addWidget(self.btn_help)
        fn.addRow(row_rp)
        pv.addWidget(g_net)

        # --- Learning group
        g_learn = QtWidgets.QGroupBox("Learning")
        fl = QtWidgets.QVBoxLayout(g_learn)
        fl.setSpacing(8)

        mode_row = QtWidgets.QHBoxLayout()
        mode_row.setSpacing(4)
        self.mode_group = QtWidgets.QButtonGroup(self)
        self.mode_group.setExclusive(True)
        modes = [
            (0, "Watch", "Lessons on real moving strings, drawn live."),
            (1, "Fast", "Same real moving-string lessons in background, nothing drawn."),
            (2, "Calculated", "Fast envelope training (~5 s), loaded onto the real moving strings."),
        ]
        self.mode_buttons: list[QtWidgets.QPushButton] = []
        for idx, title, tip in modes:
            b = QtWidgets.QPushButton(title)
            b.setObjectName("mode")
            b.setCheckable(True)
            b.setToolTip(tip)
            self.mode_group.addButton(b, idx)
            mode_row.addWidget(b)
            self.mode_buttons.append(b)
        self.mode_buttons[2].setChecked(True)
        self.mode_group.idToggled.connect(lambda _id, _chk: self._update_mode_desc())
        fl.addLayout(mode_row)

        self.lbl_mode = QtWidgets.QLabel()
        self.lbl_mode.setWordWrap(True)
        self.lbl_mode.setStyleSheet(f"color: {SOFT}; font-size: 8.5pt;")
        fl.addWidget(self.lbl_mode)
        self._update_mode_desc()

        obs_row = QtWidgets.QHBoxLayout()
        obs_row.setSpacing(4)
        obs_lbl = QtWidgets.QLabel("Rule:")
        obs_lbl.setStyleSheet(f"color: {SOFT};")
        obs_row.addWidget(obs_lbl)
        self.obs_group = QtWidgets.QButtonGroup(self)
        self.obs_group.setExclusive(True)
        self.obs_buttons: list[QtWidgets.QPushButton] = []
        for idx, title, tip in (
            (0, "ln V (log)", "Contrastive ∂(ln V)/∂L: cancels P'/P and quantizes strings to 0.5λ."),
            (1, "V (no log)", "Contrastive ∂V/∂L (no logarithm): no quantization, fails to learn."),
        ):
            b = QtWidgets.QPushButton(title)
            b.setObjectName("mode")
            b.setCheckable(True)
            b.setToolTip(tip)
            self.obs_group.addButton(b, idx)
            obs_row.addWidget(b, stretch=1)
            self.obs_buttons.append(b)
        self.obs_buttons[0].setChecked(True)
        self.obs_group.idClicked.connect(self._on_obs_change)
        fl.addLayout(obs_row)

        self.btn_main = QtWidgets.QPushButton("Start learning")
        self.btn_main.setObjectName("primary")
        self.btn_main.clicked.connect(self._main_action)
        fl.addWidget(self.btn_main)

        self.btn_one = QtWidgets.QPushButton("+1 moving-string lesson")
        self.btn_one.clicked.connect(self._one_lesson)
        fl.addWidget(self.btn_one)
        pv.addWidget(g_learn)

        # --- Test group
        g_test = QtWidgets.QGroupBox("Test (no teacher)")
        ft = QtWidgets.QFormLayout(g_test)
        self.lbl_now = QtWidgets.QLabel("—")
        self.lbl_now.setStyleSheet("font-size: 14pt; font-weight: bold;")
        ft.addRow("Right now:", self.lbl_now)

        self.lbl_past = QtWidgets.QLabel("none yet")
        self.lbl_past.setWordWrap(True)
        self.lbl_past.setStyleSheet(f"color: {SOFT};")
        ft.addRow("Tests alone:", self.lbl_past)

        lbl_thresh = QtWidgets.QLabel(
            f"<span style='color:{ORANGE_HEX}'>Yes</span>: 0° ± {VALID_DEG:.0f}° &nbsp;|&nbsp; "
            f"<span style='color:{BLUE_HEX}'>No</span>: 180° ± {VALID_DEG:.0f}°<br>"
            f"Requires <b>amp &gt; {VALID_AMP:.2f}</b>"
        )
        lbl_thresh.setWordWrap(True)
        lbl_thresh.setStyleSheet(f"color: {SOFT}; font-size: 8.5pt;")
        ft.addRow("Valid rule:", lbl_thresh)

        self.btn_shake = QtWidgets.QPushButton("Shake")
        self.btn_shake.setToolTip("Restart free oscillators from random phases while keeping the learned strings")
        self.btn_shake.clicked.connect(self._shake)
        ft.addRow(self.btn_shake)
        pv.addWidget(g_test)

        # --- View group
        g_view = QtWidgets.QGroupBox("View")
        fv = QtWidgets.QFormLayout(g_view)
        self.sld_speed = QtWidgets.QSlider(Qt.Horizontal)
        self.sld_speed.setRange(1, 100)
        self.sld_speed.setValue(30)
        fv.addRow("Speed:", self.sld_speed)

        self.sld_zoom = QtWidgets.QSlider(Qt.Horizontal)
        self.sld_zoom.setRange(2, 40)
        self.sld_zoom.setValue(10)
        self.sld_zoom.setToolTip("Visual wave amplitude only (real string motion is small)")
        fv.addRow("Wave height:", self.sld_zoom)
        pv.addWidget(g_view)

        pv.addStretch(1)
        root.addWidget(panel)

        self.status = QtWidgets.QLabel()
        self.statusBar().addWidget(self.status)
        self.statusBar().addPermanentWidget(QtWidgets.QLabel(
            f"<span style='color:{ORANGE_HEX}'>&#9679;</span> yes, 0° &nbsp;&nbsp; "
            f"<span style='color:{BLUE_HEX}'>&#9679;</span> no, 180° &nbsp;&nbsp; "
            f"<span style='color:{SOFT}'>click any oscillator to flip/mute</span>"
        ))

        QtGui.QShortcut(QtGui.QKeySequence(Qt.Key_Space), self, activated=self._toggle_pause)
        self.cmb_task.currentIndexChanged.connect(self._reset)
        self.spn_hidden.valueChanged.connect(self._reset)
        self.spn_seed.valueChanged.connect(self._reset)

        self._sync_ui()
        self.timer = QtCore.QTimer(self)
        self.timer.timeout.connect(self._tick)
        self.timer.start(30)

    def _update_mode_desc(self):
        descs = {
            0: "Watch: real moving-string lessons drawn live (slowest, shows waves while learning).",
            1: "Fast: real moving-string lessons in background until 5 consecutive 4/4 lessons.",
            2: "Calculated: fast envelope training (~5 s), then loaded onto the real moving strings.",
        }
        self.lbl_mode.setText(descs.get(self.mode_group.checkedId(), ""))

    def _current_omega(self) -> float:
        if hasattr(self, "freq_group") and hasattr(self, "freq_values"):
            idx = self.freq_group.checkedId()
            if 0 <= idx < len(self.freq_values):
                return self.freq_values[idx]
        return 3.00

    def _current_observable(self) -> str:
        if hasattr(self, "obs_group") and self.obs_group.checkedId() == 1:
            return "V"
        return "lnV"

    def _make_lessons(self, task: str, hidden: int, seed: int) -> MovingLessons:
        th = float(np.clip(0.32 / max(hidden + 1, 4), 0.015, 0.045)) if hidden != 16 else 0.020
        return MovingLessons(
            task=task,
            hidden=hidden,
            p=Params(omega=self._current_omega(), units=100, thickness=th, motor=0.5),
            seed=seed,
            dt=0.008,
            observable=self._current_observable(),
        )

    def _on_obs_change(self, _idx: int):
        obs = self._current_observable()
        self.lessons.observable = obs
        self.statusBar().showMessage(
            f"Learning rule set to {'∂(ln V)/∂L (log)' if obs == 'lnV' else '∂V/∂L (no log)'}.", 4000,
        )

    def _on_freq_jump(self, idx: int):
        """Live frequency jump: change driving frequency omega WITHOUT resetting string lengths L."""
        if self.fast_worker or self.calc_worker:
            return
        om = self.freq_values[idx]
        if abs(om - self.lessons.p.omega) < 1e-9:
            return
        was_learning = self.lessons.learning
        self.lessons.set_frequency(om)
        self.lessons.set_learning(was_learning)
        self.tests = []
        self.shaken_t = self.lessons.m.t if (self.taught and not was_learning) else None
        self.tested_t = None
        self.statusBar().showMessage(
            f"Frequency jumped to ω = {om:.2f} (λ = {self.lessons.lam:.1f}) — string lengths kept! "
            "Press Start learning to watch re-adaptation.",
            6000,
        )
        self._sync_ui()
        self._refresh()

    def _stop_workers(self):
        if self.fast_worker:
            self.fast_worker.stop_flag = True
            self.fast_worker.wait()
            self.fast_worker = None
        if self.calc_worker:
            self.calc_worker.stop_flag = True
            self.calc_worker.wait()
            self.calc_worker = None

    def _show_drawing(self):
        self.canvas.setCurrentWidget(self.drawing)

    def _show_waiting(self):
        if not self.fast_worker:
            return
        h = self.fast_worker.results
        streak = next((k for k, x in enumerate(reversed(h)) if x < 1.0), len(h))
        self.waiting.show_state(
            "wait" if self.playing else "paused",
            "Wait, learning" if self.playing else "Paused",
            f"lesson {len(h) + 1} of {FAST_LIMIT} at most     {self.fast_clock:.0f} s\n"
            + (f"last answers {100 * h[-1]:.0f}% right     " if h else "")
            + f"{streak} of {SURE_STREAK} lessons in a row all right",
            streak / SURE_STREAK,
            self.fast_clock,
        )

    def _start_fast(self):
        self._stop_workers()
        self.show_calc = False
        self.taught = True
        self.shaken_t = None
        self.tested_t = None
        self.tests = []
        self.playing = True
        self.fast_clock = 0.0
        self.fast_worker = FastWorker(self.lessons)
        self.fast_worker.finished.connect(self._fast_done)
        self.canvas.setCurrentWidget(self.waiting)
        self._show_waiting()
        self._sync_ui()
        self.fast_worker.start()

    def _remove_teacher_from_waiting(self):
        self._stop_workers()
        self.lessons.set_learning(False)
        self._show_drawing()
        self._sync_ui()
        self._refresh()

    def _reset(self):
        self._stop_workers()
        self._show_drawing()
        self.lessons = self._make_lessons(
            self.cmb_task.currentText(),
            self.spn_hidden.value(),
            self.spn_seed.value(),
        )
        self.drawing.build(self.lessons)
        self.hist_panel.lessons = self.lessons
        self.calc_curve = []
        self.show_calc = False
        self.taught = False
        self.shaken_t = None
        self.tested_t = None
        self.tests = []
        self._sync_ui()
        self._refresh()

    def _toggle_pause(self):
        self.playing = not self.playing
        if self.fast_worker:
            self.fast_worker.paused = not self.playing
        self._sync_ui()

    def _build_help_dialog(self) -> QtWidgets.QDialog:
        dlg = QtWidgets.QDialog(self)
        dlg.setWindowTitle("Quick Guide — Wave-Coupled Oscillator Network")
        dlg.resize(560, 520)
        lay = QtWidgets.QVBoxLayout(dlg)
        txt = QtWidgets.QTextBrowser(dlg)
        txt.setOpenExternalLinks(True)
        txt.setStyleSheet(
            f"QTextBrowser {{ background: {CANVAS}; color: {TEXT}; border: 1px solid {EDGE}; "
            f"border-radius: 5px; padding: 10px; font-size: 9.5pt; }}"
        )
        txt.setHtml(f"""
        <h3 style="color:{ORANGE_HEX}; margin-top:0">What you are seeing</h3>
        <p>The four panels show all four truth-table cases of the selected Boolean task
        (<b>XOR</b>, <b>NAND</b>, <b>AND</b>, <b>OR</b>) running live on 100-segment vibrating elastic strings
        of fixed thickness and continuously adaptable lengths.</p>
        <ul>
          <li><b>Oscillators:</b> <b style="color:{ORANGE_HEX}">Orange</b> = 0° (Yes),
              <b style="color:{BLUE_HEX}">Blue</b> = 180° (No), <b>Grey</b> = near 90° or weak amplitude,
              <b>Black</b> = muted hidden node.</li>
          <li><b>Strings:</b> <b style="color:{ORANGE_HEX}">Orange</b> = in-phase harmonic (1.0λ, 2.0λ),
              <b style="color:{BLUE_HEX}">Blue</b> = antiphase harmonic (0.5λ, 1.5λ, 2.5λ),
              <b>Grey</b> = off-resonance (e.g. 1.25λ, 1.75λ).</li>
          <li><b>Valid answer rule:</b> Output phase within <b>±{VALID_DEG:.0f}°</b> of the expected sign
              <b>and</b> amplitude <b>amp &gt; {VALID_AMP:.2f}</b> (shown below each output angle).</li>
        </ul>

        <h3 style="color:{ORANGE_HEX}">Quick 30-second walkthrough</h3>
        <ol>
          <li><b>Train quickly:</b> Keep <b>Calculated</b> and <b>ln V (log)</b> selected and press
              <b>Start learning</b> (~5 s). Watch the length histogram collapse onto 1.0λ, 1.5λ, 2.0λ.</li>
          <li><b>Test without the teacher:</b> Press <b>Shake</b> to restart hidden and output oscillators
              from random phases while keeping the learned string lengths.</li>
          <li><b>Try a live frequency jump:</b> Click <b>Freq ω: 3.75</b>. Physical lengths stay fixed, so
              strings immediately fall off resonance (grey) and accuracy drops. Press <b>Start learning</b>
              again (without Reset) to watch the network re-discover the new harmonics without knowing λ.</li>
          <li><b>Compare without the logarithm:</b> Press <b>Reset</b>, switch <b>Rule</b> to
              <b>V (no log)</b>, and press <b>Start learning</b> — strings fail to quantize and XOR stays unsolved.</li>
        </ol>

        <h3 style="color:{ORANGE_HEX}">Interactive controls</h3>
        <ul>
          <li><b>Watch / Fast / Calculated:</b> <i>Watch</i> trains live on the moving strings; <i>Fast</i>
              runs the same moving-string lessons in the background without drawing; <i>Calculated</i> trains
              in ~5 s using the envelope model and loads the learned lengths onto the live strings.</li>
          <li><b>Click A, B, or ref (R)</b> in any panel to smoothly flip its input phase (0° ↔ 180°).</li>
          <li><b>Click any hidden oscillator</b> to mute (black) or resume it across all four panels.</li>
          <li><b>Click the output oscillator</b> to flip the expected answer for that truth-table case.</li>
          <li>Press <b>Space</b> at any time to pause or resume.</li>
        </ul>
        """)
        lay.addWidget(txt)
        btn_close = QtWidgets.QPushButton("Close", dlg)
        btn_close.clicked.connect(dlg.accept)
        lay.addWidget(btn_close, alignment=Qt.AlignRight)
        return dlg

    def _show_help(self):
        self._build_help_dialog().exec()

    def _main_action(self):
        if self.calc_worker:
            self._stop_workers()
            self._sync_ui()
            return
        if self.fast_worker or self.canvas.currentWidget() is self.waiting:
            self._remove_teacher_from_waiting()
            return
        if self.lessons.learning:
            self.lessons.set_learning(False)
            self._sync_ui()
            return

        self.taught = True
        self.shaken_t = None
        self.tested_t = None
        self.tests = []

        mode = self.mode_group.checkedId()
        if mode == 0:
            self.show_calc = False
            self._show_drawing()
            self.lessons.set_learning(True)
        elif mode == 1:
            self._start_fast()
            return
        else:
            self.show_calc = True
            self._show_drawing()
            self.calc_curve = []
            self.calc_worker = CalcWorker(
                self.lessons.task, self.lessons.hidden, self.lessons.L,
                self.spn_seed.value(), self.lessons.p, self._current_observable(),
            )
            self.calc_worker.progress.connect(self._on_calc_progress)
            self.calc_worker.finished.connect(self._calc_done)
            self.calc_worker.start()
        self._sync_ui()

    def _on_calc_progress(self, L, curve):
        self.lessons.set_lengths(L)
        self.calc_curve = curve

    def _calc_done(self):
        self.calc_worker = None
        self.lessons.set_learning(False)
        self._shake()
        self._sync_ui()

    def _fast_done(self):
        w = self.fast_worker
        if w is None or not w.isFinished():
            return
        self.fast_worker = None
        done = f"{len(w.results)} lessons in {self.fast_clock:.0f} s."
        if w.learnt:
            self.waiting.show_state(
                "ready",
                "Ready: it has learnt",
                f"{done}  The last {SURE_STREAK} were all right.\n\nNow press Remove the teacher.",
                1.0,
                self.fast_clock,
            )
        else:
            last = f"Last lesson: {100 * w.results[-1]:.0f}% right.\n" if w.results else ""
            self.waiting.show_state(
                "failed",
                "Not learnt yet",
                f"{done}  {last}\nTry More lessons, or Reset with another seed.",
                0.0,
                self.fast_clock,
            )
        QtWidgets.QApplication.beep()
        QtWidgets.QApplication.alert(self)
        self._sync_ui()

    def _one_lesson(self):
        if self.fast_worker or self.calc_worker:
            return
        self.taught = True
        was = self.lessons.learning
        self.lessons.run_lesson()
        self.lessons.set_learning(was)
        self._sync_ui()
        self._refresh()

    def _shake(self):
        if self.fast_worker or self.calc_worker:
            return
        if self.lessons.learning:
            self.lessons.set_learning(False)
        self.lessons.shake()
        self.shaken_t = self.lessons.m.t
        self.tested_t = None
        self._sync_ui()

    def _on_click(self, k: int, i: int):
        """Click an oscillator on the network diagram to flip its phase or mute it."""
        if self.fast_worker or self.calc_worker:
            return
        ml = self.lessons
        if i < 3 or i == ml.n - 1:
            ml.switch(k, 3 if i == ml.n - 1 else i)
            what = ("A", "B", "Reference (R)")[i] if i < 3 else "Expected answer"
            val = ml.inputs[k, i] if i < 3 else ml.answer[k]
            self.statusBar().showMessage(
                f"Example {k + 1}: {what} switched to {'0° / Yes' if val > 0 else '180° / No'}.", 5000,
            )
        else:
            ml.stop(i, not ml.m.off[i])
            self.statusBar().showMessage(
                f"Hidden h{i - 2} {'stopped (black) in all examples' if ml.m.off[i] else 'resumed'}.", 5000,
            )
        if self.taught and not ml.learning:
            self.shaken_t = ml.m.t
            self.tested_t = None

    def _sync_ui(self):
        waiting_shown = self.canvas.currentWidget() is self.waiting
        busy = bool(self.fast_worker or self.calc_worker or self.lessons.learning or waiting_shown)
        if self.fast_worker or self.calc_worker:
            self.btn_main.setText("Stop")
        elif self.lessons.learning or waiting_shown:
            self.btn_main.setText("Remove the teacher")
        else:
            self.btn_main.setText("Start learning")
        for b in self.mode_buttons:
            b.setEnabled(not busy)
        for b in self.freq_buttons:
            b.setEnabled(not (self.fast_worker or self.calc_worker or waiting_shown))
        for b in self.obs_buttons:
            b.setEnabled(not (self.fast_worker or self.calc_worker or waiting_shown))
        self.btn_one.setEnabled(not (self.fast_worker or self.calc_worker or waiting_shown))
        self.btn_shake.setEnabled(not (self.fast_worker or self.calc_worker or waiting_shown))
        self.btn_pause.setText("Pause" if self.playing else "Play")

    def _advice(self, good: int) -> str:
        ml = self.lessons
        if self.canvas.currentWidget() is self.waiting:
            return {
                "ready": "It has learnt. Press <b>Remove the teacher</b>.",
                "failed": "Not learnt yet. Press <b>More lessons</b>, or <b>Reset</b> with another seed.",
                "paused": "<b>Paused.</b> Press Play (or Space) to continue.",
            }.get(self.waiting.state, "Wait: learning on real moving strings as fast as possible, nothing drawn.")
        if not self.playing:
            return "<b>Paused.</b> Press Play (or Space) to continue."
        if self.calc_worker:
            return "Wait: training with the envelope (a few seconds), then loading onto the real moving strings..."
        if ml.learning:
            h = ml.history
            if len(h) >= 3 and min(h[-3:]) == 1.0:
                return "It has learnt (3 lessons in a row all right). Press <b>Remove the teacher</b> to test it alone."
            return "Learning live on real moving strings. Move <b>Speed</b> right, or press <b>Remove the teacher</b> to test."
        if not self.taught:
            return "Choose <b>Watch</b>, <b>Fast</b>, or <b>Calculated</b>, and press <b>Start learning</b>."
        if self.shaken_t is None:
            return "Now test it alone: press <b>Shake</b>. Oscillators restart at random; the strings keep what they learnt."
        left = SETTLE_TEST - (ml.m.t - self.shaken_t)
        if left > 0:
            return f"Waiting for it to answer alone, without teacher: <b>{left:.0f} s</b> left (move Speed right to go faster)."
        if self.tested_t != self.shaken_t:
            self.tested_t = self.shaken_t
            self.tests.append(good)
        verdict = "It learnt!" if good == 4 else "Not learnt yet: give it more lessons or try another seed."
        return (
            f"Result without teacher: <b>{good} of 4</b> right. {verdict} "
            "Press <b>Shake</b> again, or <b>click</b> any oscillator (A, B, ref, hidden, output) to test."
        )

    def _tick(self):
        now = time.perf_counter()
        dt_wall, self.last_wall = now - self.last_wall, now
        waiting_shown = self.canvas.currentWidget() is self.waiting
        if waiting_shown:
            if self.fast_worker and self.playing:
                self.fast_clock += dt_wall
            if self.fast_worker:
                self._show_waiting()
        elif self.playing and not self.calc_worker:
            sp = self.sld_speed.value()
            steps = 3 if sp < 10 else int(2.2 * (1.045 ** sp))
            self.lessons.step(steps)
        self._refresh()

    def _refresh(self):
        ml = self.lessons
        waiting_shown = self.canvas.currentWidget() is self.waiting
        if not waiting_shown:
            self.drawing.refresh(ml, self.sld_zoom.value() / 10.0)

        rot = np.exp(-1j * ml.p.omega * ml.m.t)
        u_out = (ml.m.y[:, -1] - 1j * ml.m.v[:, -1] / ml.p.omega) * rot / ml.p.amplitude
        good = int((right(u_out, ml.answer, degrees=VALID_DEG) & (abs(u_out) > VALID_AMP)).sum())
        taught_now = bool(waiting_shown or self.fast_worker or self.calc_worker or (ml.learning and ml.phase == "taught"))

        self.lbl_next.setText(f"<b>Next:</b>&nbsp; {self._advice(good)}")
        self.lbl_now.setText("—" if taught_now else f"{good} of 4")
        if taught_now:
            self.lbl_now.setStyleSheet(f"font-size: 14pt; font-weight: bold; color: {SOFT};")
        elif good == 4:
            self.lbl_now.setStyleSheet(f"font-size: 14pt; font-weight: bold; color: {GREEN_HEX};")
        else:
            self.lbl_now.setStyleSheet(f"font-size: 14pt; font-weight: bold; color: {TEXT};")

        self.lbl_past.setText(", ".join(f"{t}/4" for t in self.tests[-10:]) or "none yet")

        pts = self.calc_curve if self.show_calc else list(enumerate(ml.history, 1))
        self.curve_line.setData([a for a, _ in pts], [100.0 * b for _, b in pts])
        self.curve_plot.setTitle("right answers (%)" + (", calculated" if self.show_calc else ""))

        mode = (
            "learning (calculated)" if self.calc_worker else
            f"{len(ml.history)} lessons, not drawn" if waiting_shown else
            f"lesson {ml.lesson + 1}: {'network alone' if ml.phase == 'alone' else 'teacher on'}" if ml.learning else
            "free: no teacher, strings fixed"
        )
        obs_tag = "ln V" if self._current_observable() == "lnV" else "V (no log)"
        self.status.setText(
            f"{mode}  |  ω={ml.p.omega:.2f}  |  rule: {obs_tag}  |  t={ml.m.t:.0f} s  |  "
            f"3→{ml.hidden}→1 ({ml.K} strings, {(ml.L/ml.lam).min():.2f}–{(ml.L/ml.lam).max():.2f}λ)"
        )
        self.hist_panel.update()

    def closeEvent(self, e):
        self._stop_workers()
        super().closeEvent(e)


def main():
    app = QtWidgets.QApplication(sys.argv)
    apply_theme(app)
    win = MainWindow()
    win.show()
    sys.exit(app.exec())


if __name__ == "__main__":
    main()
