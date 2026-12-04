"""Cached-background rendering for a Matplotlib figure and its moving artists."""


class FigureRenderer:
    def __init__(self, figure, artists, *, enabled=True):
        self.figure = figure
        self.canvas = figure.canvas
        self.enabled = enabled and self.canvas.supports_blit
        self.background = None
        self.artists = ()
        self.set_artists(artists)
        self.canvas.mpl_connect("draw_event", self.on_draw)
        self.canvas.mpl_connect("resize_event", self.on_resize)

    def invalidate(self):
        self.background = None

    def set_artists(self, artists):
        """Change the moving layer and invalidate the cached static layer."""
        for artist in self.artists:
            artist.set_animated(False)
        self.artists = tuple(sorted(artists, key=lambda artist: artist.get_zorder()))
        for artist in self.artists:
            artist.set_animated(self.enabled)
        self.invalidate()

    def on_draw(self, event):
        if not self.enabled:
            return
        if self.canvas.is_saving():
            # Axes export animated children; Figure-level text needs an
            # explicit draw using the export renderer, including for SVG/PDF.
            for artist in self.artists:
                if artist.axes is None:
                    artist.draw(event.renderer)
        else:
            # This callback runs before the backend presents the canvas.
            self.background = self.canvas.copy_from_bbox(self.figure.bbox)
            self.draw_artists()

    def on_resize(self, _event):
        self.invalidate()

    def draw_artists(self):
        for artist in self.artists:
            self.figure.draw_artist(artist)

    def render(self):
        if not self.enabled or self.background is None:
            self.canvas.draw_idle()
            return
        self.canvas.restore_region(self.background)
        self.draw_artists()
        self.canvas.blit(self.figure.bbox)
