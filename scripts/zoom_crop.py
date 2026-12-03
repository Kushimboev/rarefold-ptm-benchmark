"""Crop (width:height = aspect, matching the panel) of the Fig. 3C zoom render (scripts/fig3_render.py) and its flat-colour mask, from the pixels: the leftmost model oxygen at
FL of the width (room for the labels on the left), the right edge of the drawing at FR, the drawing centred vertically at CY."""
import numpy as np, matplotlib.image as mpimg
MODEL_RGB = ((0, 1, 0), (0, 0, 1), (1, 0, 1))
def zoom_crop(rd, FL=0.36, FR=0.97, CY=0.47, minh=0.80, aspect=1.16):
    zm = mpimg.imread(f"{rd}/mho67_zoom.png")[..., :3]; mk = mpimg.imread(f"{rd}/mho67_zoom_mask.png")[..., :3]
    ys, xs = np.where((zm < 0.97).any(axis=2)); x1, y0, y1 = xs.max(), ys.min(), ys.max()
    lo = min(np.where(np.all(np.abs(mk - np.array(c)) < 0.25, axis=2))[1].min() for c in MODEL_RGB)
    S = int(max((x1 + 10 - lo) / (FR - FL), aspect * (y1 - y0) / minh)); Sh = int(S / aspect); left = int(lo - FL * S); top = int((y0 + y1) / 2 - CY * Sh)
    def cut(a):
        out = np.ones((Sh, S, 3)); sy0, sx0 = max(top, 0), max(left, 0); sy1, sx1 = min(top + Sh, a.shape[0]), min(left + S, a.shape[1])
        out[sy0 - top:sy1 - top, sx0 - left:sx1 - left] = a[sy0:sy1, sx0:sx1]; return out
    return cut(zm), cut(mk)
