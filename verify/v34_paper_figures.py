import sys, os
sys.stdout.reconfigure(encoding="utf-8")

import numpy as np
from PIL import Image, ImageDraw, ImageFont

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import Report, atoms, support_matrix
from simplex import linprog_min, linprog_max

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "out")
FIG = os.path.join(os.path.dirname(HERE), "paper", "figures")
os.makedirs(OUT, exist_ok=True)
os.makedirs(FIG, exist_ok=True)

NAVY = (45, 92, 160)
FILL1 = (214, 226, 241)
FILL2 = (226, 232, 242)
FILL3 = (150, 178, 214)
INK = (28, 28, 30)
GREY = (110, 110, 112)
RED = (176, 58, 58)
WHITE = (255, 255, 255)
S = 2

def font(size):
    for name in ("arial.ttf", "Arial.ttf", "segoeui.ttf", "DejaVuSans.ttf"):
        try:
            return ImageFont.truetype(name, size * S)
        except Exception:
            continue
    return ImageFont.load_default()

class SD:

    def __init__(self, d):
        self.d = d

    def line(self, xy, **kw):
        self.d.line([(x * S, y * S) for x, y in xy], **kw)

    def rectangle(self, xy, **kw):
        x0, y0, x1, y1 = xy
        self.d.rectangle([x0 * S, y0 * S, x1 * S, y1 * S], **kw)

    def text(self, xy, txt, **kw):
        self.d.text((xy[0] * S, xy[1] * S), txt, **kw)

def canvas(w, h):
    im = Image.new("RGB", (w * S, h * S), WHITE)
    return im, SD(ImageDraw.Draw(im))

def finish(im, path):
    im = im.resize((im.width // S, im.height // S), Image.LANCZOS)
    im.save(path)
    return os.path.getsize(path)

def nice_ticks(ymax, n=4):
    raw = ymax / n
    mag = 10.0 ** np.floor(np.log10(raw))
    step = mag
    for m in (1, 2, 2.5, 5, 10):
        if m * mag >= raw:
            step = m * mag
            break
    ticks, t = [], 0.0
    while t <= ymax * 1.0001:
        ticks.append(t)
        t += step
    return ticks

def tick_label(t):
    if t == 0:
        return "0"
    if t >= 1:
        return "%.4g" % t
    return "%.4g" % t

def panel(d, box, values, xlabels, ylabel, ymax=None, fill=FILL1, title=None,
          title_y=None, yfmt=None, show_value=True):
    x0, y0, x1, y1 = box
    vals = list(values)
    top = ymax if ymax is not None else max(vals) * 1.22
    f = font(15)
    fs = font(13)

    if title:
        d.text((x0, title_y if title_y is not None else y0 - 26), title,
               font=font(17), fill=INK, anchor="lb")

    d.line([(x0, y1), (x1, y1)], fill=INK, width=2 * S)
    d.line([(x0, y0), (x0, y1)], fill=INK, width=2 * S)

    for t in nice_ticks(top):
        yy = y1 - (y1 - y0) * (t / top)
        d.line([(x0 - 6, yy), (x0, yy)], fill=INK, width=1 * S)
        d.text((x0 - 11, yy), (yfmt or "%.4g") % t, font=fs, fill=GREY, anchor="rm")

    n = len(vals)
    slot = (x1 - x0) / n
    wbar = slot * 0.5
    for i, v in enumerate(vals):
        cx = x0 + slot * i + slot / 2
        ytop = y1 - (y1 - y0) * (v / top)
        d.rectangle([cx - wbar / 2, ytop, cx + wbar / 2, y1],
                    fill=fill, outline=NAVY, width=2 * S)
        if show_value:
            d.text((cx, ytop - 7), ("%.4g" % v), font=fs, fill=INK, anchor="mb")
        d.text((cx, y1 + 9), xlabels[i], font=f, fill=INK, anchor="mt")

    d.text((x0 - 78, (y0 + y1) / 2), ylabel, font=f, fill=INK, anchor="mm")

def width_by_lp(p0, m, r):
    A, _ = support_matrix(m, r)
    y = A @ p0
    n = len(p0)
    c = np.zeros(n)
    for i, z in enumerate(atoms(m)):
        if sum(z) == m:
            c[i] = 1.0
    lo = linprog_min(c, A_eq=A, b_eq=y)
    hi = linprog_max(c, A_eq=A, b_eq=y)
    return lo["obj"], hi["obj"], hi["obj"] - lo["obj"]

def report_all():
    rep = Report("v34: figures for the observation-order-law manuscript")

    m = 4
    z = atoms(m)
    raw = np.array([np.exp(-0.62 * sum(zz)) for zz in z])
    p0 = raw / raw.sum()

    widths = {}
    for r in (1, 2, 3):
        lo, hi, w = width_by_lp(p0, m, r)
        widths[r] = w
        rep.close("width_m4_r%d" % r, w, 6)
        print("    m=4 r=%d  [%.8f, %.8f]" % (r, lo, hi))

    even = [p0[i] for i, zz in enumerate(z) if sum(zz) % 2 == 0]
    odd = [p0[i] for i, zz in enumerate(z) if sum(zz) % 2 == 1]
    g = min(even) + min(odd)
    rep.close("gap_closed_m4", g, 9)
    rep.check("LP width at r=m-1 equals min_even + min_odd",
              abs(widths[3] - g) < 1e-9,
              "LP=%.9f closed=%.9f" % (widths[3], g))

    unif = []
    for mm in (2, 3, 4, 5):
        u = np.ones(2 ** mm) / 2 ** mm
        lo, hi, w = width_by_lp(u, mm, mm - 1)
        unif.append(w)
        rep.close("uniform_width_m%d" % mm, w, 9)
        rep.check("uniform m=%d width equals 2^(1-m)" % mm,
                  abs(w - 2.0 ** (1 - mm)) < 1e-9,
                  "LP=%.9f 2^(1-m)=%.9f" % (w, 2.0 ** (1 - mm)))

    ratios = []
    for mm in (2, 3, 4, 5, 6):
        M = 2 ** mm
        r0 = 1.0 / M
        var_event = r0 * (1 - r0)
        var_parity = 1.0 / (M * M)
        ratios.append(var_event / var_parity)
        rep.close("efficiency_ratio_m%d" % mm, var_event / var_parity, 6)
        rep.check("efficiency ratio m=%d equals 2^m-1" % mm,
                  abs(var_event / var_parity - (M - 1)) < 1e-9,
                  "ratio=%.9f M-1=%d" % (var_event / var_parity, M - 1))

    noise = [(1.0 - 2.0 * e) ** 2 for e in np.linspace(0.0, 0.5, 26)]
    rep.close("noise_info_at_eta_0p25", (1.0 - 2 * 0.25) ** 2, 6)

    return rep, dict(widths=[widths[1], widths[2], widths[3]],
                     unif=unif, ratios=ratios, noise=noise)

def figure1(widths, unif, path):
    W, H = 1500, 620
    im, d = canvas(W, H)
    d.text((W / 2, 34), "Each extra observation order narrows the interval",
           font=font(25), fill=NAVY, anchor="mt")
    d.text((W / 2, 74),
           "left: one m = 4 population   right: the uniform law, width 2^(1-m)",
           font=font(15), fill=GREY, anchor="mt")

    panel(d, (200, 180, 640, 470), widths, ["r = 1", "r = 2", "r = 3"],
          "width of R", ymax=0.42, fill=FILL1, title="one m = 4 population",
          title_y=140, yfmt="%.2f")
    panel(d, (880, 180, 1320, 470), unif, ["r = 2", "r = 3", "r = 4", "r = 5"],
          "width of R", ymax=0.60, fill=FILL2, title="uniform law",
          title_y=140, yfmt="%.2f")

    d.text((W / 2, H - 52),
           "Halving at each order is a property of the uniform law, not a law of nature.",
           font=font(15), fill=GREY, anchor="mt")
    return finish(im, path)

def figure2(ratios, noise, path):
    W, H = 1500, 620
    im, d = canvas(W, H)
    d.text((W / 2, 34), "Exponential efficiency, exponential fragility",
           font=font(25), fill=NAVY, anchor="mt")
    d.text((W / 2, 74),
           "left: variance ratio, parity estimate against direct counting   "
           "right: information left when each label is flipped with probability eta",
           font=font(14), fill=GREY, anchor="mt")

    panel(d, (200, 180, 640, 470), ratios,
          ["m = 2", "m = 3", "m = 4", "m = 5", "m = 6"],
          "variance ratio", ymax=70, fill=FILL3,
          title="efficiency ratio 2^m - 1", title_y=140, yfmt="%.0f")

    x0, y0, x1, y1 = (880, 180, 1320, 470)
    f, fs = font(15), font(13)
    d.text((x0, 140), "information left", font=font(17), fill=INK, anchor="lb")
    d.line([(x0, y1), (x1, y1)], fill=INK, width=2 * S)
    d.line([(x0, y0), (x0, y1)], fill=INK, width=2 * S)
    for t in (0.0, 0.25, 0.5, 0.75, 1.0):
        yy = y1 - (y1 - y0) * t
        d.line([(x0 - 6, yy), (x0, yy)], fill=INK, width=1 * S)
        d.text((x0 - 11, yy), "%.2f" % t, font=fs, fill=GREY, anchor="rm")
    for e in (0.0, 0.1, 0.2, 0.3, 0.4, 0.5):
        xx = x0 + (x1 - x0) * (e / 0.5)
        d.text((xx, y1 + 9), "%.1f" % e, font=f, fill=INK, anchor="mt")
    d.text((x0 - 70, (y0 + y1) / 2), "info left", font=f, fill=INK, anchor="mm")
    d.text(((x0 + x1) / 2, y1 + 44), "flip probability eta", font=f, fill=INK, anchor="mt")

    pts = []
    for i, v in enumerate(noise):
        e = 0.5 * i / (len(noise) - 1)
        pts.append((x0 + (x1 - x0) * (e / 0.5), y1 - (y1 - y0) * v))
    d.line(pts, fill=RED, width=3 * S, joint="curve")
    d.text((x0 + 40, y0 + 26), "zero at eta = 1/2", font=fs, fill=RED, anchor="lt")

    d.text((W / 2, H - 52),
           "One member with eta = 1/2 destroys the signal completely; more samples cannot help.",
           font=font(15), fill=GREY, anchor="mt")
    return finish(im, path)

if __name__ == "__main__":
    rep, data = report_all()
    s1 = figure1(data["widths"], data["unif"], os.path.join(FIG, "fig1_gap_vs_order.png"))
    s2 = figure2(data["ratios"], data["noise"], os.path.join(FIG, "fig2_efficiency_fragility.png"))
    rep.close("fig1_bytes", float(s1), 0)
    rep.close("fig2_bytes", float(s2), 0)
    rep.write(os.path.join(OUT, "v34.json"))
    nfail = sum(1 for c in rep.checks if not c["pass_"])
    print("\n%d checks, %d failed" % (len(rep.checks), nfail))
    sys.exit(1 if nfail else 0)
