"""Matplotlib desktop UI; numerical routines remain in separate modules."""

import argparse
from time import perf_counter

import matplotlib
import matplotlib.pyplot as plt
from matplotlib.backend_bases import MouseButton
from matplotlib.widgets import Button, RadioButtons, Slider
import numpy as np

from .curve import CubicBezier, example_curves
from .motion import build_table, motion_parameters, motion_speeds
from .playback import PlaybackClock
from .quadrature import QUADRATURE_RULES
from .rendering import FigureRenderer


FRAME_INTERVAL_MS = 20
CURVE_SAMPLES = 600
SPEED_SAMPLES = 401


class MotionLab:
    def __init__(self, animate=True):
        self.curve = example_curves()["s_curve"]
        self.method, self.q = "gauss", 2
        self.duration = 5.0
        self.m = 64
        self.playback = PlaybackClock(clock=lambda: perf_counter())
        self.dragging = None
        self._create_figure()
        self._connect_events()
        self._motion_artists = [self.uniform_dot, self.arc_dot, self.clock_info]
        self._preview_artists = [self.path, self.control, *self.labels]
        self.renderer = FigureRenderer(self.fig, self._motion_artists, enabled=animate)
        self.timer = self.fig.canvas.new_timer(interval=FRAME_INTERVAL_MS) if animate else None
        if self.timer is not None:
            self.timer.add_callback(self.tick)
        self.rebuild()

    @property
    def running(self):
        return self.playback.running

    @property
    def elapsed(self):
        return self.playback.elapsed

    @property
    def anchor(self):
        return self.playback.anchor

    @property
    def frame_gap(self):
        return self.playback.frame_gap

    def _create_figure(self):
        self.fig = plt.figure(figsize=(12, 8))
        self.fig.canvas.manager.set_window_title("Bézier Motion Lab")
        self.ax = self.fig.add_axes([0.07, 0.36, 0.58, 0.56])
        self.speed_ax = self.fig.add_axes([0.73, 0.48, 0.24, 0.43])
        self.ax.set(xlim=(-1, 4), ylim=(-3, 4), xlabel="x", ylabel="y",
                    title="Drag P0…P3 | orange: uniform t | blue: arc lookup")
        self.ax.set_aspect("equal", adjustable="box")
        self.ax.grid(alpha=0.25)
        self.speed_ax.set(title="Instantaneous speed (chain rule)", xlabel="tau [s]", ylabel="distance / s")
        self.speed_ax.grid(alpha=0.25)
        self.uniform_speed, = self.speed_ax.plot([], [], color="#ea580c", label="uniform t")
        self.arc_speed, = self.speed_ax.plot([], [], color="#0284c7", label="arc lookup")
        self.target_speed = self.speed_ax.axhline(0, color="0.4", ls=":", label="v target")
        self.speed_ax.legend(fontsize=8)
        self.control, = self.ax.plot([], [], "o--", color="0.5", markersize=10, picker=10)
        self.path, = self.ax.plot([], [], color="#334155", lw=2)
        self.uniform_dot, = self.ax.plot([], [], "o", color="#ea580c", ms=13, alpha=0.8)
        self.arc_dot, = self.ax.plot([], [], "o", color="#0284c7", ms=8)
        self.labels = [self.ax.text(*p, f"  P{i}") for i, p in enumerate(self.curve.points)]
        self.info = self.fig.text(0.07, 0.255, "", family="monospace", fontsize=10, va="top")
        self.clock_info = self.fig.text(0.07, 0.155, "", family="monospace", fontsize=10)
        self.fig.text(0.07, 0.025,
                      "t: curve parameter   |   tau: simulation time   |   "
                      "Speed plot updates on drag release   |   Close window to exit", fontsize=9)
        self.m_slider = Slider(self.fig.add_axes([0.14, 0.10, 0.40, 0.025]),
                               "m panels", 4, 512, valinit=self.m, valstep=1)
        self.t_slider = Slider(self.fig.add_axes([0.14, 0.06, 0.40, 0.025]),
                               "T [s]", 1, 20, valinit=self.duration, valstep=0.25)
        self.rules = RadioButtons(self.fig.add_axes([0.72, 0.25, 0.25, 0.16]),
                                  [rule.label for rule in QUADRATURE_RULES], active=1)
        self.play_button = Button(self.fig.add_axes([0.61, 0.08, 0.15, 0.06]), "Play / Pause")
        self.reset_button = Button(self.fig.add_axes([0.80, 0.08, 0.15, 0.06]), "Restart")

    def _connect_events(self):
        self.m_slider.on_changed(self.change_m)
        self.t_slider.on_changed(self.change_duration)
        self.rules.on_clicked(self.change_rule)
        self.play_button.on_clicked(self.toggle)
        self.reset_button.on_clicked(self.restart)
        self.fig.canvas.mpl_connect("button_press_event", self.press)
        self.fig.canvas.mpl_connect("motion_notify_event", self.drag)
        self.fig.canvas.mpl_connect("button_release_event", self.release)
        self.fig.canvas.mpl_connect("close_event", self.on_close)

    def on_close(self, _event):
        self.playback.stop()
        self._sync_timer()

    def render(self):
        self.renderer.render()

    def _sync_timer(self):
        if self.timer is not None:
            if self.running:
                self.timer.start()
            else:
                self.timer.stop()

    def rebuild(self):
        self.table = build_table(self.curve, self.m, self.method, self.q)
        self._update_curve()
        self._update_speed_plot()
        self._update_info()
        self.renderer.invalidate()
        self.restart()

    def _update_curve(self):
        self.control.set_data(self.curve.points.T)
        self.path.set_data(self.curve.position(np.linspace(0, 1, CURVE_SAMPLES)).T)
        for label, point in zip(self.labels, self.curve.points):
            label.set_position(point)

    def _update_speed_plot(self):
        tau = np.linspace(0, self.duration, SPEED_SAMPLES)
        uniform, arc = motion_speeds(self.curve, self.table, tau, self.duration)
        self.uniform_speed.set_data(tau, uniform)
        self.arc_speed.set_data(tau, arc)
        target_speed = self.table.length/self.duration
        self.target_speed.set_ydata([target_speed, target_speed])
        self.speed_ax.relim()
        self.speed_ax.autoscale_view()
        self.speed_ax.set_xlim(0, self.duration)

    def _update_info(self):
        self.info.set_text(f"L_est = {self.table.length:.8f}   v_target = L_est/T = {self.table.length/self.duration:.6f}\n"
                           f"m = {self.m}   q = {self.q if self.method == 'gauss' else 'N/A'}   "
                           f"g evaluations = {self.table.evaluations}\n"
                           "Speed plot: one-sided at lookup knots; valid during motion (0 < tau < T).")

    def change_m(self, value):
        self.m = int(value)
        self.rebuild()

    def change_duration(self, value):
        self.duration = float(value)
        self.rebuild()

    def change_rule(self, label):
        rule = next(rule for rule in QUADRATURE_RULES if rule.label == label)
        self.method, self.q = rule.method, rule.q or 2
        self.rebuild()

    def restart(self, _event=None):
        self.playback.reset()
        self.update_markers(0.0)
        self.render()
        if self.running and self.timer is not None:
            self.timer.start()

    def toggle(self, _event=None):
        if self.running:
            self.playback.pause(self.duration)
            self.update_markers(self.elapsed)
            self.render()
        else:
            if self.elapsed >= self.duration:
                self.restart()
            self.playback.start(self.duration)
        self._sync_timer()

    def update_markers(self, tau):
        uniform, arc, target = motion_parameters(self.table, tau, self.duration)
        pu, pa = self.curve.position(uniform), self.curve.position(arc)
        self.uniform_dot.set_data([pu[0]], [pu[1]])
        self.arc_dot.set_data([pa[0]], [pa[1]])
        self.clock_info.set_text(f"tau={tau:.3f}/{self.duration:.2f}s   t_arc={float(arc):.5f}   "
                                 f"s_target={float(target):.5f}\n"
                                 f"Largest observed frame gap={self.frame_gap*1000:.1f}ms "
                                 "(display timing only)")

    def tick(self, _frame=None):
        if not self.running:
            return
        tau = self.playback.sample(self.duration)
        if not self.running:
            self._sync_timer()
        self.update_markers(tau)
        self.render()

    def press(self, event):
        if event.inaxes != self.ax or event.button != MouseButton.LEFT:
            return
        pixels = self.ax.transData.transform(self.curve.points)
        distances = np.linalg.norm(pixels-np.array([event.x, event.y]), axis=1)
        index = int(np.argmin(distances))
        if distances[index] <= 15:
            self.dragging = index
            self.playback.stop()
            self.playback.reset()
            self._sync_timer()
            self.renderer.set_artists([*self._preview_artists, *self._motion_artists])
            self.update_markers(0.0)
            self.render()

    def drag(self, event):
        if self.dragging is None or event.inaxes != self.ax or event.xdata is None or event.ydata is None:
            return
        points = self.curve.points.copy()
        points[self.dragging] = [event.xdata, event.ydata]
        self.curve = CubicBezier(points)
        # Preview geometry immediately; defer arc table/speed axes until release.
        self._update_curve()
        self.update_markers(0.0)
        self.render()

    def release(self, _event):
        if self.dragging is not None:
            self.dragging = None
            self.renderer.set_artists(self._motion_artists)
            self.rebuild()


def select_interactive_backend(backend=None):
    """Find a working desktop canvas before creating the lab or animation."""
    candidates = ([backend] if backend else
                  [matplotlib.get_backend(), "TkAgg", "QtAgg", "GTK3Agg",
                   "GTK4Agg", "WXAgg", "MacOSX"])
    attempted = set()
    failures = []
    for candidate in candidates:
        if candidate.lower() in attempted:
            continue
        attempted.add(candidate.lower())
        probe = None
        try:
            plt.switch_backend(candidate)
            probe = plt.figure()
            if probe.canvas.required_interactive_framework is None:
                failures.append(f"{candidate}: not a desktop GUI backend")
                continue
            return
        except (ImportError, RuntimeError, ValueError) as exc:
            failures.append(f"{candidate}: {exc}")
        finally:
            if probe is not None:
                plt.close(probe)
    raise RuntimeError(
        "Cannot open the desktop GUI. Install a GUI toolkit and run in a desktop "
        "session (Arch Linux: sudo pacman -S tk; "
        "Debian/Ubuntu: sudo apt install python3-tk; then use --backend TkAgg). "
        "Alternatively, install PySide6 into this "
        "Python environment and use --backend QtAgg. "
        "For image output without a desktop, use --snapshot results/gui.png.\n"
        + "\n".join(failures)
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--snapshot", help="Save an initial UI image instead of opening a window")
    mode.add_argument("--backend", help="Desktop Matplotlib backend, e.g. TkAgg or QtAgg")
    args = parser.parse_args()
    if args.snapshot:
        plt.switch_backend("Agg")
    else:
        try:
            select_interactive_backend(args.backend)
        except RuntimeError as exc:
            parser.error(str(exc))
    lab = MotionLab(animate=not bool(args.snapshot))
    if args.snapshot:
        lab.fig.savefig(args.snapshot, dpi=150)
        plt.close(lab.fig)
    else:
        plt.show()


if __name__ == "__main__":
    main()
