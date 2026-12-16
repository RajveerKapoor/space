"""Extract Vogl+20 (1911.04444) max-likelihood fit spectra from the vector figures.

The arXiv source ships Plots/MLFits/max_like_<sn>_<n>.pdf.  Each figure shows the
observed spectrum (black) and the TARDIS-emulator best fit (blue,
rgb(26.67%,46.67%,66.67%)).  We convert to SVG with pdftocairo, read the path
coordinates, and calibrate the axes from the tick marks + tick labels
(pdftotext -bbox).  Output: one npz per figure with lam/flux of every curve and
the legend numbers (T_ph, v_ph, n for D06 and TARDIS).

usage: python -I extract_v20_fits.py <pdf_dir> <out_dir>
"""
import re
import subprocess
import sys
from pathlib import Path

import numpy as np

BLUE = 'rgb(26.66626%, 46.665955%, 66.665649%)'
BLACK = 'rgb(0%, 0%, 0%)'


def words(pdf):
    out = subprocess.run(['pdftotext', '-bbox', str(pdf), '-'], capture_output=True, text=True).stdout
    w = []
    for m in re.finditer(r'xMin="([\d.]+)" yMin="([\d.]+)" xMax="([\d.]+)" yMax="([\d.]+)">([^<]*)</word>', out):
        x0, y0, x1, y1 = map(float, m.groups()[:4])
        w.append(((x0 + x1) / 2, (y0 + y1) / 2, m.group(5)))
    return w


def paths(svg):
    s = Path(svg).read_text()
    res = []
    for m in re.finditer(r'<path([^>]*)/>', s):
        p = m.group(1)
        d = re.search(r' d="([^"]*)"', p)
        if not d:
            continue
        pts = np.array([(float(a), float(b)) for _, a, b in re.findall(r'([ML]) ([-\d.e]+) ([-\d.e]+)', d.group(1))])
        st = re.search(r'stroke="([^"]*)"', p)
        tr = re.search(r'transform="matrix\(([^)]*)\)"', p)
        mat = tuple(float(v) for v in tr.group(1).split(',')) if tr else (1, 0, 0, 1, 0, 0)
        if len(pts) == 0:
            continue
        a, b, c, dd, e, f = mat
        X = a * pts[:, 0] + c * pts[:, 1] + e
        Y = b * pts[:, 0] + dd * pts[:, 1] + f
        res.append(dict(col=st.group(1) if st else None, x=X, y=Y, n=len(pts)))
    return res


def isnum(t):
    try:
        float(t.replace('−', '-'))
        return True
    except ValueError:
        return False


def calibrate(ps, ws):
    """Return functions page-x -> lambda and page-y -> flux (1e-14 cgs)."""
    # tick marks: 2-point segments of length ~3.5 pt
    vt, ht = [], []
    for p in ps:
        if p['n'] != 2:
            continue
        dx, dy = np.ptp(p['x']), np.ptp(p['y'])
        if dx < 1e-3 and 2.0 < dy < 5.0:
            vt.append((p['x'][0], p['y'].max()))
        if dy < 1e-3 and 2.0 < dx < 5.0:
            ht.append((p['y'][0], p['x'].min()))
    num = [(x, y, float(t.replace('−', '-'))) for x, y, t in ws if isnum(t)]
    # x ticks: label directly below the tick (larger page y), within 3 pt in x
    xs, lx = [], []
    for x, yb in vt:
        c = [(abs(nx - x), v) for nx, ny, v in num if abs(nx - x) < 3 and 0 < ny - yb < 20 and v >= 1000]
        if c:
            xs.append(x); lx.append(min(c)[1])
    ys, ly = [], []
    for y, xl in ht:
        c = [(abs(ny - y), v) for nx, ny, v in num if abs(ny - y) < 3 and 0 < xl - nx < 25 and v < 100]
        if c:
            ys.append(y); ly.append(min(c)[1])
    px = np.polyfit(xs, lx, 1)
    py = np.polyfit(ys, ly, 1)
    rx = np.max(np.abs(np.polyval(px, xs) - lx))
    ry = np.max(np.abs(np.polyval(py, ys) - ly))
    return px, py, (len(xs), rx, len(ys), ry)


def legend(ws):
    """Return {'D06': (T, v, n), 'TARDIS': (T, v, n)} from the table in the figure."""
    rows = {}
    for lab in ('D06', 'TARDIS', 'Diff'):
        hit = [(x, y) for x, y, t in ws if t == lab and x < 100]
        if not hit:
            continue
        x0, y0 = hit[0]
        vals = sorted([(x, t) for x, y, t in ws if abs(y - y0) < 1.0 and x > x0 + 20 and isnum(t)])
        rows[lab] = [float(t.replace('−', '-')) for _, t in vals]
    title = ' '.join(t for x, y, t in ws if x > 160 and 50 < y < 90)
    return rows, title


def main(pdfdir, outdir):
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    for pdf in sorted(Path(pdfdir).glob('max_like_*.pdf')):
        svg = outdir / (pdf.stem + '.svg')
        subprocess.run(['pdftocairo', '-svg', str(pdf), str(svg)], check=True)
        ps = paths(svg)
        ws = words(pdf)
        px, py, q = calibrate(ps, ws)
        rows, title = legend(ws)
        # y-axis unit: the exponent printed in the rotated label '[10^-14 erg s-1 A-1 cm-2]'
        ex = [t for x, y, t in ws if x < 22 and re.fullmatch(r'[−-]1\d', t)]
        expo = -float(ex[0][1:])
        curves = {}
        k = {'obs': 0, 'mod': 0}
        for p in ps:
            if p['n'] < 40 or p['col'] not in (BLUE, BLACK):
                continue
            tag = 'mod' if p['col'] == BLUE else 'obs'
            lam = np.polyval(px, p['x'])
            fl = np.polyval(py, p['y'])
            curves[f'{tag}{k[tag]}_lam'] = lam
            curves[f'{tag}{k[tag]}_flux'] = fl * 10.0 ** expo
            k[tag] += 1
        np.savez(outdir / (pdf.stem + '.npz'), **curves,
                 legend=np.array(repr(rows)), title=np.array(title))
        rng = {kk: (round(v.min()), round(v.max())) for kk, v in curves.items() if kk.endswith('_lam')}
        print(pdf.stem, 'unit 1e%d' % expo, '| ticks x', q[0], 'res', round(q[1], 2), 'y', q[2], 'res', round(q[3], 4),
              '|', title, '|', rows, '|', rng)


if __name__ == '__main__':
    main(sys.argv[1], sys.argv[2])
