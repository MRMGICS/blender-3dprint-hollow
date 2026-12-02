"""Draw two orthogonal vertical sections of the verified STL geometry."""

import numpy as np
from PIL import Image, ImageDraw, ImageFont


def slice_segments(projected, heights, level):
    below = projected < level
    cut = below.any(axis=1) & ~below.all(axis=1)
    xz = heights[cut]
    distances = projected[cut] - level
    crossed = (distances < 0) != (np.roll(distances, 1, axis=1) < 0)
    left = xz[crossed]
    right = np.roll(xz, 1, axis=1)[crossed]
    start = distances[crossed]
    end = np.roll(distances, 1, axis=1)[crossed]
    return (left + (right - left) * (start / (start - end))[:, None]).reshape(-1, 2, 2)


def get_sections(outer, inner, along, normal, center):
    original_xy = outer[:, :, :2].astype(np.float64) - center
    cavity_xy = inner[:, :, :2].astype(np.float64) - center
    outer_projected, inner_projected = original_xy @ normal, cavity_xy @ normal
    smaller, larger = inner_projected.min(1), inner_projected.max(1)
    level = smaller.min() * 0.4997 + larger.max() * 0.5003
    if not np.any((smaller < level) & (level < larger)):
        active = smaller < larger
        positions = (smaller[active] + larger[active]) / 2
        level = positions[np.abs(positions - level).argmin()]
    outer_plane = np.stack((original_xy @ along, outer[:, :, 2]), axis=-1)
    inner_plane = np.stack((cavity_xy @ along, inner[:, :, 2]), axis=-1)
    return (slice_segments(outer_projected, outer_plane, level),
            slice_segments(inner_projected, inner_plane, level))


def paint_section(draw, segments, origin, scale, fill, outline):
    x0, y0 = origin
    pixels = segments * np.array([scale, -scale]) + np.array([x0, y0])
    xa, xb = pixels[:, 0, 0], pixels[:, 1, 0]
    ya, yb = pixels[:, 0, 1], pixels[:, 1, 1]
    for row in range(int(min(ya.min(), yb.min())), int(max(ya.max(), yb.max())) + 1):
        y = row + 0.5
        active = (ya < y) != (yb < y)
        x = np.sort(xa[active] + (xb[active] - xa[active]) * (y - ya[active]) / (yb[active] - ya[active]))
        if len(x) % 2:
            raise ValueError("A preview section did not form a closed outline.")
        for lo, hi in zip(x[::2], x[1::2]):
            draw.line((lo, row, hi, row), fill=fill)
    for first, second in pixels:
        draw.line((*first, *second), fill=outline, width=3)


def draw_preview(path, outer, inner, metrics):
    xy = outer[:, :, :2].reshape(-1, 2).astype(np.float64)
    center = xy.mean(axis=0)
    _, directions = np.linalg.eigh(np.cov(xy.T))
    major = directions[:, -1]
    if major[0] < 0:
        major = -major
    minor = np.array([-major[1], major[0]])
    sections = [get_sections(outer, inner, major, minor, center),
                get_sections(outer, inner, minor, major, center)]

    width, height, supersample = 1440, 700, 2
    image = Image.new("RGB", (width * supersample, height * supersample), "#F7F4EF")
    draw = ImageDraw.Draw(image)

    def label(x, y, value, size, color="#302920"):
        font = ImageFont.load_default(size=size * supersample)
        draw.text((x * supersample, y * supersample), value, fill=color, font=font)

    def rectangle(x0, y0, x1, y1, fill, outline=None):
        bounds = tuple(value * supersample for value in (x0, y0, x1, y1))
        draw.rounded_rectangle(bounds, radius=12 * supersample, fill=fill, outline=outline, width=supersample)

    target = metrics["target_wall_mm"]
    extent = " x ".join(f"{dimension:.1f}" for dimension in metrics["extent_mm"])
    remaining_l = metrics["shell_volume_mm3"] / 1_000_000
    reduction = metrics["reduction_percent"]
    label(45, 38, f"Hollow shell  /  {target:g} mm nominal wall", 48)
    label(46, 108, f"{extent} mm   |   {remaining_l:.3g} L shell volume   |   {reduction:.1f}% geometric volume removed", 25, "#574E46")

    geometry = [section[0] for section in sections]
    spans = [np.ptp(section[:, :, 0]) for section in geometry]
    total = width - 2 * 44 - 20
    first_width = min(total - 315, max(315, int(total * spans[0] / sum(spans))))
    panel_widths = [first_width, total - first_width]
    z_min, z_max = float(outer[:, :, 2].min()), float(outer[:, :, 2].max())
    scale = min(*(float(w - 60) / span for w, span in zip(panel_widths, spans)), 310 / (z_max - z_min))
    panel_x = 44
    for (exterior, cavity), panel_width, title in zip(sections, panel_widths,
                                                     ("Longitudinal section", "Transverse section")):
        rectangle(panel_x, 171, panel_x + panel_width, 585, "#FFFCF7", "#E8E1D7")
        label(panel_x + 21, 190, title, 25)
        midpoint = (exterior[:, :, 0].min() + exterior[:, :, 0].max()) / 2
        origin = ((panel_x + panel_width / 2 - midpoint * scale) * supersample,
                  (552 + z_min * scale) * supersample)
        paint_section(draw, exterior, origin, scale * supersample, "#955C36", "#694026")
        paint_section(draw, cavity, origin, scale * supersample, "#D8E6E9", "#537583")
        panel_x += panel_width + 20

    rectangle(44, 625, 75, 651, "#955C36")
    label(87, 624, "Shell", 23)
    rectangle(173, 625, 204, 651, "#D8E6E9", "#537583")
    label(216, 624, "Cavity", 23)

    candidates = [value * 10 ** power for power in range(-6, 7) for value in (1, 2, 5)]
    scale_mm = min(candidates, key=lambda value: abs(np.log(value * scale / 95)))
    scale_px = scale_mm * scale
    left = (width - 220) * supersample
    right = (width - 220 + scale_px) * supersample
    y = 640 * supersample
    draw.line((left, y, right, y), fill="#574E46", width=2 * supersample)
    for x in (left, right):
        draw.line((x, y - 5 * supersample, x, y + 5 * supersample), fill="#574E46", width=2 * supersample)
    label(width - 205 + scale_px, 625, f"{scale_mm:g} mm", 20, "#574E46")
    image.resize((width, height), Image.Resampling.LANCZOS).save(path)



