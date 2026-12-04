"""Monotonic playback state, independent of plotting and GUI timers."""

from dataclasses import dataclass, field
from time import perf_counter
from typing import Callable


@dataclass
class PlaybackClock:
    clock: Callable[[], float] = perf_counter
    running: bool = field(default=False, init=False)
    elapsed: float = field(default=0.0, init=False)
    anchor: float = field(init=False)
    last_frame: float | None = field(default=None, init=False)
    frame_gap: float = field(default=0.0, init=False)

    def __post_init__(self):
        self.reset()

    def reset(self):
        """Return to the start, preserving whether playback is running."""
        self.elapsed = 0.0
        self.anchor = self.clock()
        self.last_frame = None
        self.frame_gap = 0.0

    def start(self, duration):
        if self.elapsed >= duration:
            self.reset()
        self.anchor = self.clock()
        self.running = True
        self.last_frame = None

    def pause(self, duration):
        if self.running:
            self.elapsed = min(duration, self.elapsed + self.clock() - self.anchor)
        self.stop()

    def stop(self):
        self.running = False
        self.last_frame = None

    def sample(self, duration):
        """Read simulation time and finish playback at the chosen duration."""
        if not self.running:
            return self.elapsed
        now = self.clock()
        if self.last_frame is not None:
            self.frame_gap = max(self.frame_gap, now - self.last_frame)
        self.last_frame = now
        tau = min(duration, self.elapsed + now - self.anchor)
        if tau >= duration:
            self.running = False
            self.elapsed = duration
        return tau
