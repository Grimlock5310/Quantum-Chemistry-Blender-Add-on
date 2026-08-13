"""Dependency-free SVG plotting for spectra and NCI scatter plots.

SVG is the primary 2-D publication output: it is vector, resolution
independent, accepted by every journal, and readable by Illustrator/Inkscape
for final touch-ups.  A parallel Blender-native renderer
(:mod:`quantum_chem_renderer.blender.plot2d`) produces the same plot as scene
geometry when a high-resolution raster in the same visual style as the 3-D
figure is wanted.

Everything is written with explicit physical units: figure size in millimetres,
font size in points, so a figure made for a 85 mm single column really is
85 mm wide.
"""

from __future__ import annotations

import math
import os
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np

MM_PER_INCH = 25.4
PT_PER_INCH = 72.0


def _esc(s: str) -> str:
    return (str(s).replace("&", "&amp;").replace("<", "&lt;")
            .replace(">", "&gt;").replace('"', "&quot;"))


def _fmt(v: float) -> str:
    return ("%.3f" % v).rstrip("0").rstrip(".")


class Axis:
    def __init__(self, vmin: float, vmax: float, label: str = "",
                 reverse: bool = False, log: bool = False):
        self.vmin = float(vmin)
        self.vmax = float(vmax)
        self.label = label
        self.reverse = reverse
        self.log = log

    def span(self) -> float:
        s = self.vmax - self.vmin
        return s if abs(s) > 1e-30 else 1.0

    def ticks(self, target: int = 6) -> List[float]:
        return nice_ticks(self.vmin, self.vmax, target)


def nice_ticks(vmin: float, vmax: float, target: int = 6) -> List[float]:
    """Human-friendly tick positions (1/2/5 x 10^n)."""
    if not np.isfinite(vmin) or not np.isfinite(vmax) or vmax <= vmin:
        return [vmin, vmax]
    raw = (vmax - vmin) / max(1, target)
    mag = 10.0 ** math.floor(math.log10(raw))
    for m in (1.0, 2.0, 2.5, 5.0, 10.0):
        step = m * mag
        if raw <= step:
            break
    start = math.ceil(vmin / step) * step
    out = []
    x = start
    while x <= vmax + step * 1e-6:
        out.append(round(x, 12))
        x += step
    return out


def tick_label(v: float) -> str:
    if v == 0:
        return "0"
    a = abs(v)
    if a >= 1e5 or a < 1e-3:
        e = int(math.floor(math.log10(a)))
        m = v / (10.0 ** e)
        return "%.1f×10%s" % (m, _superscript(e))
    if a >= 100:
        return "%.0f" % v
    if a >= 10:
        return "%.1f" % v if abs(v - round(v)) > 1e-9 else "%.0f" % v
    if a >= 1:
        return "%.2f" % v if abs(v - round(v, 1)) > 1e-9 else "%.1f" % v
    return "%.3g" % v


_SUP = {"-": "⁻", "0": "⁰", "1": "¹", "2": "²", "3": "³", "4": "⁴",
        "5": "⁵", "6": "⁶", "7": "⁷", "8": "⁸", "9": "⁹"}


def _superscript(n: int) -> str:
    return "".join(_SUP.get(c, c) for c in str(n))


class SVGPlot:
    """A single-panel plot on a millimetre canvas."""

    def __init__(self, width_mm: float = 85.0, height_mm: float = 62.0,
                 margin_mm: Tuple[float, float, float, float] = (14, 4, 12, 3),
                 font_pt: float = 8.0, font_family: str = "Arial, Helvetica, sans-serif",
                 background: Optional[str] = "#ffffff",
                 line_width_mm: float = 0.35, foreground: str = "#000000"):
        self.w = float(width_mm)
        self.h = float(height_mm)
        # margins: left, right, bottom, top
        self.ml, self.mr, self.mb, self.mt = margin_mm
        self.font_pt = float(font_pt)
        self.font_family = font_family
        self.background = background
        self.fg = foreground
        self.lw = float(line_width_mm)
        self.body: List[str] = []
        self.defs: List[str] = []
        self.x_axis = Axis(0.0, 1.0)
        self.y_axis = Axis(0.0, 1.0)
        self.title = ""
        self.legend: List[Tuple[str, str]] = []
        self._clip_id = "plotclip"

    # -- geometry ---------------------------------------------------------
    @property
    def plot_w(self) -> float:
        return max(1.0, self.w - self.ml - self.mr)

    @property
    def plot_h(self) -> float:
        return max(1.0, self.h - self.mb - self.mt)

    def sx(self, v) -> np.ndarray:
        a = self.x_axis
        t = (np.asarray(v, dtype=np.float64) - a.vmin) / a.span()
        if a.reverse:
            t = 1.0 - t
        return self.ml + t * self.plot_w

    def sy(self, v) -> np.ndarray:
        a = self.y_axis
        t = (np.asarray(v, dtype=np.float64) - a.vmin) / a.span()
        if a.reverse:
            t = 1.0 - t
        return self.mt + (1.0 - t) * self.plot_h

    def font_mm(self, scale: float = 1.0) -> float:
        return self.font_pt * scale * MM_PER_INCH / PT_PER_INCH

    # -- primitives -------------------------------------------------------
    def polyline(self, x, y, color: str = "#000000", width: Optional[float] = None,
                 dash: Optional[str] = None, opacity: float = 1.0,
                 clip: bool = True) -> None:
        px, py = self.sx(x), self.sy(y)
        if px.size < 2:
            return
        pts = " ".join("%s,%s" % (_fmt(a), _fmt(b)) for a, b in zip(px, py))
        self.body.append(
            '<polyline points="%s" fill="none" stroke="%s" stroke-width="%s" '
            'stroke-linejoin="round" stroke-linecap="round" opacity="%s"%s%s/>'
            % (pts, color, _fmt(width if width is not None else self.lw),
               _fmt(opacity), ' stroke-dasharray="%s"' % dash if dash else "",
               ' clip-path="url(#%s)"' % self._clip_id if clip else ""))

    def filled(self, x, y, y0: float = 0.0, color: str = "#3366cc",
               opacity: float = 0.25) -> None:
        px, py = self.sx(x), self.sy(y)
        p0 = self.sy(np.full_like(np.asarray(x, dtype=np.float64), y0))
        pts = " ".join("%s,%s" % (_fmt(a), _fmt(b)) for a, b in zip(px, py))
        pts += " " + " ".join("%s,%s" % (_fmt(a), _fmt(b))
                              for a, b in zip(px[::-1], p0[::-1]))
        self.body.append(
            '<polygon points="%s" fill="%s" opacity="%s" stroke="none" '
            'clip-path="url(#%s)"/>' % (pts, color, _fmt(opacity), self._clip_id))

    def sticks(self, x, heights, color: str = "#888888",
               width: Optional[float] = None, baseline: float = 0.0) -> None:
        px = self.sx(x)
        py = self.sy(heights)
        p0 = self.sy(np.full(px.shape, baseline))
        w = _fmt(width if width is not None else self.lw * 0.8)
        for a, b, c in zip(px, py, p0):
            self.body.append(
                '<line x1="%s" y1="%s" x2="%s" y2="%s" stroke="%s" '
                'stroke-width="%s" clip-path="url(#%s)"/>'
                % (_fmt(a), _fmt(c), _fmt(a), _fmt(b), color, w, self._clip_id))

    def scatter(self, x, y, color="#3366cc", radius_mm: float = 0.25,
                opacity: float = 0.6, per_point_color: Optional[Sequence[str]] = None,
                max_points: int = 60000) -> None:
        px, py = self.sx(x), self.sy(y)
        n = px.size
        step = max(1, int(math.ceil(n / float(max_points))))
        r = _fmt(radius_mm)
        for i in range(0, n, step):
            c = per_point_color[i] if per_point_color is not None else color
            self.body.append(
                '<circle cx="%s" cy="%s" r="%s" fill="%s" opacity="%s" '
                'stroke="none" clip-path="url(#%s)"/>'
                % (_fmt(px[i]), _fmt(py[i]), r, c, _fmt(opacity), self._clip_id))

    def text(self, x_mm: float, y_mm: float, s: str, anchor: str = "middle",
             size_scale: float = 1.0, color: Optional[str] = None,
             rotate: float = 0.0, baseline: str = "auto",
             weight: str = "normal") -> None:
        fs = self.font_mm(size_scale)
        tr = ' transform="rotate(%s %s %s)"' % (_fmt(rotate), _fmt(x_mm),
                                                _fmt(y_mm)) if rotate else ""
        self.body.append(
            '<text x="%s" y="%s" font-family="%s" font-size="%s" fill="%s" '
            'text-anchor="%s" dominant-baseline="%s" font-weight="%s"%s>%s</text>'
            % (_fmt(x_mm), _fmt(y_mm), self.font_family, _fmt(fs),
               color or self.fg, anchor, baseline, weight, tr, _esc(s)))

    def vline(self, xv: float, color: str = "#999999", dash: str = "2,1.5",
              width: Optional[float] = None) -> None:
        px = float(self.sx(xv))
        self.body.append(
            '<line x1="%s" y1="%s" x2="%s" y2="%s" stroke="%s" stroke-width="%s" '
            'stroke-dasharray="%s" clip-path="url(#%s)"/>'
            % (_fmt(px), _fmt(self.mt), _fmt(px), _fmt(self.mt + self.plot_h),
               color, _fmt(width if width is not None else self.lw * 0.7),
               dash, self._clip_id))

    # -- frame ------------------------------------------------------------
    def draw_frame(self, x_ticks: Optional[Sequence[float]] = None,
                   y_ticks: Optional[Sequence[float]] = None,
                   tick_len_mm: float = 1.2, box: bool = True,
                   grid: bool = False) -> None:
        L, T = self.ml, self.mt
        W, H = self.plot_w, self.plot_h
        xt = list(x_ticks) if x_ticks is not None else self.x_axis.ticks()
        yt = list(y_ticks) if y_ticks is not None else self.y_axis.ticks()

        if grid:
            for v in xt:
                px = float(self.sx(v))
                self.body.append(
                    '<line x1="%s" y1="%s" x2="%s" y2="%s" stroke="#e6e6e6" '
                    'stroke-width="%s"/>' % (_fmt(px), _fmt(T), _fmt(px),
                                             _fmt(T + H), _fmt(self.lw * 0.6)))
            for v in yt:
                py = float(self.sy(v))
                self.body.append(
                    '<line x1="%s" y1="%s" x2="%s" y2="%s" stroke="#e6e6e6" '
                    'stroke-width="%s"/>' % (_fmt(L), _fmt(py), _fmt(L + W),
                                             _fmt(py), _fmt(self.lw * 0.6)))

        if box:
            self.body.append(
                '<rect x="%s" y="%s" width="%s" height="%s" fill="none" '
                'stroke="%s" stroke-width="%s"/>'
                % (_fmt(L), _fmt(T), _fmt(W), _fmt(H), self.fg, _fmt(self.lw)))
        else:
            for x1, y1, x2, y2 in ((L, T + H, L + W, T + H), (L, T, L, T + H)):
                self.body.append(
                    '<line x1="%s" y1="%s" x2="%s" y2="%s" stroke="%s" '
                    'stroke-width="%s"/>' % (_fmt(x1), _fmt(y1), _fmt(x2),
                                             _fmt(y2), self.fg, _fmt(self.lw)))

        fs = self.font_mm()
        for v in xt:
            px = float(self.sx(v))
            if px < L - 0.01 or px > L + W + 0.01:
                continue
            self.body.append(
                '<line x1="%s" y1="%s" x2="%s" y2="%s" stroke="%s" '
                'stroke-width="%s"/>' % (_fmt(px), _fmt(T + H), _fmt(px),
                                         _fmt(T + H - tick_len_mm), self.fg,
                                         _fmt(self.lw)))
            self.text(px, T + H + tick_len_mm + fs * 0.85, tick_label(v),
                      anchor="middle")
        for v in yt:
            py = float(self.sy(v))
            if py < T - 0.01 or py > T + H + 0.01:
                continue
            self.body.append(
                '<line x1="%s" y1="%s" x2="%s" y2="%s" stroke="%s" '
                'stroke-width="%s"/>' % (_fmt(L), _fmt(py), _fmt(L + tick_len_mm),
                                         _fmt(py), self.fg, _fmt(self.lw)))
            self.text(L - tick_len_mm * 0.8, py + fs * 0.35, tick_label(v),
                      anchor="end")

        if self.x_axis.label:
            self.text(L + W * 0.5, self.h - fs * 0.15, self.x_axis.label,
                      anchor="middle")
        if self.y_axis.label:
            self.text(fs * 0.95, T + H * 0.5, self.y_axis.label,
                      anchor="middle", rotate=-90)
        if self.title:
            self.text(L + W * 0.5, T - fs * 0.5, self.title, anchor="middle",
                      size_scale=1.1, weight="bold")

    def draw_legend(self, x_frac: float = 0.98, y_frac: float = 0.04,
                    anchor: str = "end") -> None:
        if not self.legend:
            return
        fs = self.font_mm()
        x = self.ml + self.plot_w * x_frac
        y = self.mt + self.plot_h * y_frac + fs
        for label, color in self.legend:
            self.body.append(
                '<line x1="%s" y1="%s" x2="%s" y2="%s" stroke="%s" '
                'stroke-width="%s"/>'
                % (_fmt(x - fs * 3.2), _fmt(y - fs * 0.3), _fmt(x - fs * 1.6),
                   _fmt(y - fs * 0.3), color, _fmt(self.lw * 1.4)))
            self.text(x - fs * 1.2, y, label, anchor="start" if anchor == "end"
                      else anchor)
            y += fs * 1.35

    # -- colour bar -------------------------------------------------------
    def colorbar(self, cmap_samples: np.ndarray, vmin: float, vmax: float,
                 label: str = "", x_mm: Optional[float] = None,
                 y_mm: Optional[float] = None, w_mm: float = 3.0,
                 h_mm: Optional[float] = None, horizontal: bool = False,
                 negative_text: str = "", positive_text: str = "") -> None:
        """Draw a colour bar from RGB samples (shape (N, 3), 0-1 floats)."""
        n = cmap_samples.shape[0]
        gid = "cbgrad%d" % len(self.defs)
        stops = "".join(
            '<stop offset="%s" stop-color="rgb(%d,%d,%d)"/>'
            % (_fmt(i / max(1, n - 1)), int(255 * c[0]), int(255 * c[1]),
               int(255 * c[2]))
            for i, c in enumerate(cmap_samples))
        if horizontal:
            self.defs.append('<linearGradient id="%s" x1="0" y1="0" x2="1" y2="0">'
                             '%s</linearGradient>' % (gid, stops))
        else:
            self.defs.append('<linearGradient id="%s" x1="0" y1="1" x2="0" y2="0">'
                             '%s</linearGradient>' % (gid, stops))
        fs = self.font_mm()
        if horizontal:
            bw = w_mm if w_mm > 10 else self.plot_w * 0.6
            bh = h_mm if h_mm else 2.5
            x = x_mm if x_mm is not None else self.ml + (self.plot_w - bw) * 0.5
            y = y_mm if y_mm is not None else self.mt + self.plot_h + fs * 2.2
        else:
            bw = w_mm
            bh = h_mm if h_mm else self.plot_h * 0.6
            x = x_mm if x_mm is not None else self.ml + self.plot_w + 1.5
            y = y_mm if y_mm is not None else self.mt + (self.plot_h - bh) * 0.5
        self.body.append(
            '<rect x="%s" y="%s" width="%s" height="%s" fill="url(#%s)" '
            'stroke="%s" stroke-width="%s"/>'
            % (_fmt(x), _fmt(y), _fmt(bw), _fmt(bh), gid, self.fg,
               _fmt(self.lw * 0.8)))
        if horizontal:
            self.text(x, y + bh + fs, tick_label(vmin), anchor="middle")
            self.text(x + bw, y + bh + fs, tick_label(vmax), anchor="middle")
            if label:
                self.text(x + bw * 0.5, y - fs * 0.4, label, anchor="middle")
            if negative_text:
                self.text(x, y - fs * 0.4, negative_text, anchor="start",
                          size_scale=0.85)
            if positive_text:
                self.text(x + bw, y - fs * 0.4, positive_text, anchor="end",
                          size_scale=0.85)
        else:
            self.text(x + bw + 0.6, y + bh + fs * 0.3, tick_label(vmin),
                      anchor="start")
            self.text(x + bw + 0.6, y + fs * 0.3, tick_label(vmax),
                      anchor="start")
            if label:
                self.text(x + bw * 0.5, y - fs * 0.5, label, anchor="middle")
            if negative_text:
                self.text(x + bw + 0.6, y + bh + fs * 1.5, negative_text,
                          anchor="start", size_scale=0.8)
            if positive_text:
                self.text(x + bw + 0.6, y - fs * 1.4, positive_text,
                          anchor="start", size_scale=0.8)

    # -- output -----------------------------------------------------------
    def to_svg(self) -> str:
        clip = ('<clipPath id="%s"><rect x="%s" y="%s" width="%s" height="%s"/>'
                '</clipPath>' % (self._clip_id, _fmt(self.ml), _fmt(self.mt),
                                 _fmt(self.plot_w), _fmt(self.plot_h)))
        bg = ('<rect width="100%%" height="100%%" fill="%s"/>' % self.background
              ) if self.background else ""
        return (
            '<?xml version="1.0" encoding="UTF-8" standalone="no"?>\n'
            '<svg xmlns="http://www.w3.org/2000/svg" version="1.1" '
            'width="%smm" height="%smm" viewBox="0 0 %s %s">\n'
            '<defs>%s%s</defs>\n%s\n%s\n</svg>\n'
            % (_fmt(self.w), _fmt(self.h), _fmt(self.w), _fmt(self.h),
               clip, "".join(self.defs), bg, "\n".join(self.body)))

    def save(self, path: str) -> str:
        from . import paths as qpaths
        path = qpaths.normalize(path)
        d = os.path.dirname(path)
        if d:
            os.makedirs(qpaths.extended(d), exist_ok=True)
        with open(qpaths.extended(path), "w", encoding="utf-8", newline="\n") as fh:
            fh.write(self.to_svg())
        return path


# ---------------------------------------------------------------------------
# High-level figures
# ---------------------------------------------------------------------------
def rgb_hex(c) -> str:
    return "#%02x%02x%02x" % tuple(int(round(255 * max(0.0, min(1.0, v))))
                                   for v in c[:3])


def spectrum_figure(spectrum, title: str = "", show_sticks: bool = True,
                    color: str = "#1f4e9c", stick_color: str = "#9c1f1f",
                    width_mm: float = 90.0, height_mm: float = 62.0,
                    fill: bool = False, x_range: Optional[Tuple[float, float]] = None,
                    y_max: Optional[float] = None,
                    annotate_lambda_max: bool = True,
                    font_pt: float = 8.0,
                    background: Optional[str] = "#ffffff") -> SVGPlot:
    """Publication figure for one UV/Vis spectrum."""
    p = SVGPlot(width_mm, height_mm, font_pt=font_pt, background=background)
    x, y = spectrum.x, spectrum.y
    if x.size == 0:
        p.x_axis = Axis(0, 1, spectrum.x_label)
        p.y_axis = Axis(0, 1, spectrum.y_label)
        p.title = title
        p.draw_frame()
        p.text(p.ml + p.plot_w / 2, p.mt + p.plot_h / 2,
               "no transitions", anchor="middle")
        return p

    xr = x_range or (float(x.min()), float(x.max()))
    ymax = y_max if y_max is not None else float(y.max()) * 1.08
    if ymax <= 0:
        ymax = 1.0
    p.x_axis = Axis(xr[0], xr[1], spectrum.x_label)
    p.y_axis = Axis(0.0, ymax, spectrum.y_label)
    p.title = title
    p.draw_frame()

    if show_sticks and spectrum.transitions:
        sx, sf = spectrum.stick_positions()
        if sf.size and sf.max() > 0:
            scaled = sf / sf.max() * ymax * 0.55
            p.sticks(sx, scaled, color=stick_color)
    if fill:
        p.filled(x, y, 0.0, color=color, opacity=0.15)
    p.polyline(x, y, color=color, width=p.lw * 1.5)

    if annotate_lambda_max:
        lm = spectrum.lambda_max()
        if lm is not None:
            p.vline(lm, color="#bbbbbb")
            p.text(float(p.sx(lm)) + 1.0, p.mt + p.font_mm() * 1.4,
                   "%s %s" % (tick_label(lm),
                              "nm" if spectrum.axis == "nm" else
                              ("eV" if spectrum.axis == "ev" else "cm⁻¹")),
                   anchor="start", size_scale=0.85, color="#555555")
    return p


def spectra_overlay(spectra: Sequence, labels: Sequence[str],
                    colors: Optional[Sequence[str]] = None,
                    title: str = "", width_mm: float = 90.0,
                    height_mm: float = 62.0, normalize: bool = False,
                    x_range: Optional[Tuple[float, float]] = None,
                    font_pt: float = 8.0) -> SVGPlot:
    """Overlay several spectra on identical axes for direct comparison."""
    p = SVGPlot(width_mm, height_mm, font_pt=font_pt)
    valid = [s for s in spectra if s.x.size]
    if not valid:
        return p
    default = ["#1f4e9c", "#c1440e", "#1b7837", "#762a83", "#b8860b", "#00838f"]
    cols = list(colors) if colors else [default[i % len(default)]
                                        for i in range(len(valid))]
    lo = min(float(s.x.min()) for s in valid)
    hi = max(float(s.x.max()) for s in valid)
    if x_range:
        lo, hi = x_range
    ymax = max(1.0 if normalize else float(s.y.max()) for s in valid) * 1.08
    p.x_axis = Axis(lo, hi, valid[0].x_label)
    p.y_axis = Axis(0.0, ymax,
                    "Normalised absorbance" if normalize else valid[0].y_label)
    p.title = title
    p.draw_frame()
    for s, lab, c in zip(valid, labels, cols):
        y = s.y / s.y.max() if (normalize and s.y.max() > 0) else s.y
        p.polyline(s.x, y, color=c, width=p.lw * 1.4)
        p.legend.append((lab, c))
    p.draw_legend()
    return p


def nci_scatter_figure(sign_l2_rho: np.ndarray, rdg: np.ndarray,
                       cmap_samples: np.ndarray, vmin: float, vmax: float,
                       title: str = "", width_mm: float = 75.0,
                       height_mm: float = 62.0, rdg_max: float = 2.0,
                       font_pt: float = 8.0,
                       max_points: int = 40000) -> SVGPlot:
    """The classic RDG vs sign(lambda2)rho scatter, coloured by the same map
    used for the 3-D isosurface so the two panels are directly comparable."""
    p = SVGPlot(width_mm, height_mm, font_pt=font_pt, margin_mm=(15, 10, 12, 4))
    x = np.asarray(sign_l2_rho, dtype=np.float64)
    y = np.asarray(rdg, dtype=np.float64)
    m = np.isfinite(x) & np.isfinite(y) & (y <= rdg_max)
    x, y = x[m], y[m]
    if x.size == 0:
        return p
    p.x_axis = Axis(vmin, vmax, "sign(λ₂)ρ (a.u.)")
    p.y_axis = Axis(0.0, rdg_max, "Reduced density gradient")
    p.title = title
    p.draw_frame(grid=False)

    n = x.size
    step = max(1, int(math.ceil(n / float(max_points))))
    xs, ys = x[::step], y[::step]
    t = np.clip((xs - vmin) / max(1e-30, (vmax - vmin)), 0, 1)
    idx = (t * (cmap_samples.shape[0] - 1)).astype(int)
    cols = [rgb_hex(cmap_samples[i]) for i in idx]
    p.scatter(xs, ys, per_point_color=cols, radius_mm=0.18, opacity=0.55,
              max_points=max_points)
    p.colorbar(cmap_samples, vmin, vmax, label="sign(λ₂)ρ",
               negative_text="attractive", positive_text="repulsive")
    return p
