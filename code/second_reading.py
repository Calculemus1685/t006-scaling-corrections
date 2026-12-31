"""Second, independent reading of the SLAC-214 tables by a digit classifier (numpy, scipy).

The tables are line-printer output with a fixed pitch. Every digit is cut out of the page image and classified by
a linear classifier trained on the OTHER nine pages, so no page is read by a classifier that has seen it. Labels for
training come from the first reading; a wrong label among thousands does not carry over to another page.
Output: every digit where the classifier prefers another digit than the first reading -> results/second_reading.json.
Needs the page images of SLAC-214 at 300 dpi (h49.png ... h58.png, see README).
"""
import json
import multiprocessing as mp
import os
for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ.setdefault(_v, '1')
from pathlib import Path
import numpy as np
from PIL import Image
from scipy import ndimage

ROOT = Path(__file__).resolve().parent.parent
PAGES = ROOT / "literature/pdf/r214/pages"
H, W = 22, 17            # digit window
PITCH = 16.6
DX, DY = 5, 3            # search range, pixels
# digit centres and the centres of the gaps between characters, pixels from the first digit of W, page 49 left
DIGIT = {"W": [0, 33, 51, 68], "s": [166, 183, 200, 248, 266], "a": [431, 448, 498, 516], "b": [616, 633, 682, 700]}
GAP = {"W": [23, 43, 59, 78], "s": [157, 175, 191, 208, 240, 257, 275], "a": [420, 441, 457, 488, 508, 525], "b": [606, 625, 672, 692, 708]}
ALL = [(f, k) for f in DIGIT for k in range(len(DIGIT[f]))]


def first_reading():
    rows = []
    for name in ("r214_raw_p85_86", "r214_raw_p87_88", "r214_raw_p89_90", "r214_final_p90", "r214_final_p91_92", "r214_final_p93_94"):
        key = None
        for line in (ROOT / f"data/transcription/{name}.txt").read_text().splitlines():
            if line.startswith("@"):
                key = line[2:]
            elif line.strip() and line[0] != "#":
                w, s, a, b = line.split()
                d = w.replace(".", "")
                for t, n in ((s.lstrip("-"), 3), (a, 2), (b, 2)):
                    m, e = t.split("e")
                    d += m.zfill(n) + "%02d" % abs(int(e))
                rows.append((name.split("_")[1], key, w, line, d))
    return rows


def row_starts(img):
    """Position of the first digit of W in every row: ink with nothing to its left, a full stop after it, digits at the pitch."""
    lab, n = ndimage.label(img)
    box = ndimage.find_objects(lab)
    out = []
    for sy, sx in box:
        h, w = sy.stop - sy.start, sx.stop - sx.start
        if not (13 <= h <= 24 and 3 <= w <= 18 and 200 < sy.start < 2800):
            continue
        y0, y1, x0 = sy.start, sy.stop, sx.stop
        if img[y0 + 3:y1 - 3, max(0, sx.start - 60):sx.start - 3].sum() > 6:
            continue
        a = img[y0 - 3:y1 + 3]
        mid = (sx.start + sx.stop) / 2 if w > 8 else sx.stop - 5
        c = [int(mid + PITCH * k) for k in (1, 2, 3, 4, 6, 24.3, 37)]
        dot = a[:, c[0] - 7:c[0] + 6]
        if dot[:10].sum() > 12 or dot[10:].sum() < 8:
            continue
        if min(a[:, q - 8:q + 9].sum() for q in c[1:4]) < 50 or a[:, int(mid + 5.2 * PITCH):int(mid + 6.4 * PITCH)].sum() > 12:
            continue
        out.append((0 if mid < 1000 else 1, (y0 + y1) / 2, mid))
    return sorted(out)


def fill(st):
    """A row missed between two found rows is put in the middle."""
    out = []
    for side in (0, 1):
        q = [r for r in st if r[0] == side]
        for a, b in zip(q, q[1:]):
            out.append(a)
            k = round((b[1] - a[1]) / 26.3)
            if 2 <= k <= 3:
                out += [(side, a[1] + (b[1] - a[1]) * j / k, a[2] + (b[2] - a[2]) * j / k) for j in range(1, k)]
        out.append(q[-1])
    return out


def fit_slots(img, rows):
    """Digit centres of one column of one page: shift and stretch of each field that put the gaps on white and the digits on ink."""
    prof = np.zeros(900)
    for _, _, y, x in rows:
        y, x = int(y), int(round(x))
        prof += img[y - 9:y + 10, x - 20:x + 880].sum(0)
    prof = ndimage.gaussian_filter1d(prof / prof.max(), 1.0)
    out = []
    for f in DIGIT:
        d, g = np.array(DIGIT[f], float), np.array(GAP[f], float)
        best = None
        for sc in np.arange(0.93, 1.035, 0.005):
            for off in range(-7, 8):
                q = prof[np.round(d * sc + off + 20).astype(int)].mean() - prof[np.round(g * sc + off + 20).astype(int)].mean()
                if best is None or q > best[0]:
                    best = (q, d * sc + off)
        out += list(best[1])
    return np.array(out)


def cut(img, y, x):
    y, x = int(round(y)), int(round(x))
    return img[y - H // 2:y - H // 2 + H, x - W // 2:x - W // 2 + W].astype(np.float32)


def features(g):
    """Two smoothings of the window, normalised."""
    a = ndimage.gaussian_filter(g, (0, 0.8, 0.8)) if g.ndim == 3 else ndimage.gaussian_filter(g, 0.8)
    a = a.reshape(len(g), -1) if g.ndim == 3 else a.reshape(1, -1)
    a = a - a.mean(1, keepdims=True)
    return a / (np.linalg.norm(a, axis=1, keepdims=True) + 1e-6)


def windows(img, y, x):
    """All shifts of the window around one slot."""
    return np.array([cut(img, y + dy, x + dx) for dy in range(-DY, DY + 1) for dx in range(-DX, DX + 1)])


def shift_of(k):
    return k // (2 * DX + 1) - DY, k % (2 * DX + 1) - DX


def match(img, y, x, tmpl):
    """Best shift and class by correlation with the mean digits."""
    f = features(windows(img, y, x))
    c = f @ tmpl.T
    k, cl = np.unravel_index(np.argmax(c), c.shape)
    return shift_of(k), cl, c.max(0), f[k]


def collect(img, line, tmpl, slots):
    """Aligned digit features of one row; the vertical drift along the row is followed."""
    _, _, y, x = line
    feats, best, ok = [], [], []
    ey = ex = 0.0
    for s in slots:
        (dy, dx), cl, c, f = match(img, y + ey, x + s + ex * 0.5, tmpl)
        ey += 0.5 * dy
        ex = 0.5 * ex + 0.5 * dx
        feats.append(f); best.append(cl); ok.append(c.max())
    return np.array(feats), np.array(best), np.array(ok)


def column(img, rows, tm, sl):
    return [collect(img, l, tm, sl) for l in rows]


def train(X, y):
    """Ridge regression on a quadratic feature map (random projection), one output per digit."""
    A = X.T @ X + 3.0 * np.eye(X.shape[1])
    return np.linalg.solve(A, X.T @ (np.eye(10)[y] - 0.1))


def lift(X, R):
    return np.concatenate([X, np.maximum(0, X @ R[0] + R[1])], 1)


def main():
    rows = first_reading()
    imgs, cols = {}, []
    for pg in range(49, 59):
        im = np.array(Image.open(PAGES / f"h{pg}.png").convert("L")) < 128
        imgs[pg] = im
        st = fill(row_starts(im))
        cols += [[(pg, *q) for q in st if q[0] == side] for side in (0, 1)]
    # which rows belong to which column: the first W of each column
    first = ["0.836", "1.397", "1.199", "1.063", "0.985", "1.019", "1.199", "0.697", "0.701", "1.596", "1.957", "1.094",
             "1.835", "1.103", "1.261", "1.675", "1.917", "1.196", "1.756", "1.439"]
    start, i = [], 0
    for k, w in enumerate(first):
        i = i + 30 if k else 0
        while rows[i][2] != w or (k and i - start[-1] < 40):
            i += 1
        start.append(i)
    start.append(len(rows))
    text = [rows[a:b] for a, b in zip(start, start[1:])]
    # mean digits from the slots, realigned a few times
    place = [fit_slots(imgs[c[0][0]], c) for c in cols]
    for c, sl in zip(cols, place):
        print(c[0][:2], np.round(sl[[0, 4, 8, 9, 12, 13, 16]]).astype(int).tolist())
    good = [(l, r, sl) for c, t, sl in zip(cols, text, place) if len(c) == len(t) for l, r in zip(c, t)]
    tm = np.zeros((10, H * W)); cnt = np.zeros(10)
    for l, r, sl in good:
        for s, d in zip(sl, r[4]):
            tm[int(d)] += features(cut(imgs[l[0]], l[2], l[3] + s)[None])[0]
    tm /= np.linalg.norm(tm, axis=1, keepdims=True)
    for it in range(3):
        new = np.zeros_like(tm); hit = tot = 0
        for l, r, sl in good[::5]:
            f, b, ok = collect(imgs[l[0]], l, tm, sl)
            for ff, bb, d in zip(f, b, r[4]):
                new[int(d)] += ff; hit += bb == int(d); tot += 1
        tm = new / np.linalg.norm(new, axis=1, keepdims=True)
        print("mean digits, round", it, "agreement %.3f" % (hit / tot), flush=True)
    # rows of all columns, aligned to the text through W (dynamic programming over insertions)
    recs = []
    unmatched = []
    with mp.Pool(10) as pool:
        allgot = pool.starmap(column, [(imgs[c[0][0]], c, tm, sl) for c, sl in zip(cols, place)], chunksize=1)
    for c, t, got in zip(cols, text, allgot):
        n, m = len(c), len(t)
        sim = np.array([[np.mean([int(q) == b for q, b in zip(r[4], g[1])]) for r in t] for g in got])
        D = np.full((n + 1, m + 1), -1e9); D[0] = -0.3 * np.arange(m + 1); D[:, 0] = -0.3 * np.arange(n + 1)
        for a in range(1, n + 1):
            for b in range(1, m + 1):
                D[a, b] = max(D[a - 1, b - 1] + sim[a - 1, b - 1], D[a - 1, b] - 0.3, D[a, b - 1] - 0.3)
        a, b = n, m
        while a or b:
            if a and b and abs(D[a, b] - D[a - 1, b - 1] - sim[a - 1, b - 1]) < 1e-9:
                recs.append((c[a - 1], t[b - 1], got[a - 1])); a -= 1; b -= 1
            elif a and abs(D[a, b] - D[a - 1, b] + 0.3) < 1e-9:
                unmatched.append(["row on the page without text", int(c[a - 1][0]), int(c[a - 1][1]), round(float(c[a - 1][2])), "".join(map(str, got[a - 1][1]))]); a -= 1
            else:
                unmatched.append(["text without row on the page", *t[b - 1][:4]]); b -= 1
    for u in unmatched:
        print(u)
    X = np.concatenate([g[0] for _, _, g in recs]).astype(np.float32)
    Y = np.concatenate([[int(q) for q in r[4]] for _, r, _ in recs])
    P = np.concatenate([[l[0]] * len(ALL) for l, _, _ in recs])
    rng = np.random.default_rng(1)
    R = (rng.normal(size=(X.shape[1], 1500)).astype(np.float32) * 1.0, rng.uniform(-0.5, 0.5, 1500).astype(np.float32))
    Z = lift(X, R)
    out = np.zeros((len(X), 10))
    for pg in range(49, 59):
        tr = P != pg
        out[~tr] = Z[~tr] @ train(Z[tr], Y[tr])
    pred = out.argmax(1)
    wrong = np.flatnonzero(pred != Y)
    print("digits", len(Y), "agreement %.4f" % (pred == Y).mean())
    flags = []
    for k in wrong:
        l, r, _ = recs[k // len(ALL)]
        q = k % len(ALL)
        flags.append(dict(page=int(l[0]), column=int(l[1]), y=round(float(l[2])), x=round(float(l[3] + place[(l[0] - 49) * 2 + l[1]][q])), table=r[0], setting=r[1], row=r[3],
                          field=ALL[q][0], position=ALL[q][1], read=int(Y[k]), classifier=int(pred[k]), margin=round(float(out[k, pred[k]] - out[k, Y[k]]), 2)))
    flags.sort(key=lambda f: -f["margin"])
    (ROOT / "results/second_reading.json").write_text(json.dumps(dict(rows=len(recs), digits=len(Y), agreement=round(float((pred == Y).mean()), 5),
                                                                     unmatched=unmatched, disagreements=flags), indent=1))
    print(len(flags), "disagreements,", sum(f["margin"] > 0.3 for f in flags), "with margin above 0.3")


if __name__ == "__main__":
    main()
