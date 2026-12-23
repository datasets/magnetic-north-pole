#!/usr/bin/env python3
"""Find the magnetic poles for every year from 1900 to 2030 with the IGRF-14 field model.

Input: archive/igrf14coeffs.txt (IAGA, CC BY 4.0, doi.org/10.5281/zenodo.14218973).
A magnetic (dip) pole is where the field points straight down (north) or up (south), that is
where the horizontal part of the field is zero on the WGS84 ellipsoid at sea level.
A geomagnetic pole is where the axis of the best-fitting bar magnet at the Earth's centre comes out.
Standard library only.
"""
import csv, math
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
A, B, RE = 6378.137, 6356.752314245, 6371.2      # WGS84 axes and the model's reference radius, km
E2 = 1 - (B / A) ** 2


def load():
    lines = [l.split() for l in open(ROOT / 'archive/igrf14coeffs.txt') if not l.startswith('#')]
    epochs = [float(x) for x in lines[1][3:-1]]
    assert epochs[0] == 1900 and epochs[-1] == 2025 and len(epochs) == 26, epochs
    coef = {}
    for l in lines[2:]:
        assert len(l) == 3 + 27, l
        coef[(l[0], int(l[1]), int(l[2]))] = [float(x) for x in l[3:]]
    assert len(coef) == 195
    return epochs, coef


EPOCHS, COEF = load()


def model(year):
    """Coefficients for 1 January of a year: straight line between 5-year models, yearly change after 2025."""
    if year >= 2025:
        return {k: v[25] + v[26] * (year - 2025) for k, v in COEF.items()}
    i = max(j for j, e in enumerate(EPOCHS) if e <= year)
    f = (year - EPOCHS[i]) / 5
    return {k: v[i] * (1 - f) + v[i + 1] * f for k, v in COEF.items()}


def horizontal(c, lat, lon):
    """North, east and down parts of the field (nT) at a geodetic position on the ellipsoid."""
    la, lo = math.radians(lat), math.radians(lon)
    n = A / math.sqrt(1 - E2 * math.sin(la) ** 2)
    x, z = n * math.cos(la), n * (1 - E2) * math.sin(la)
    r, th = math.hypot(x, z), math.atan2(x, z)              # geocentric radius, colatitude
    ct, st = math.cos(th), math.sin(th)
    P, dP = {(0, 0): 1.0}, {(0, 0): 0.0}                    # Schmidt semi-normalised Legendre functions
    for k in range(1, 14):
        f = math.sqrt((2 * k - 1) / (2 * k)) if k > 1 else 1.0
        P[k, k] = f * st * P[k - 1, k - 1]
        dP[k, k] = f * (st * dP[k - 1, k - 1] + ct * P[k - 1, k - 1])
        for m in range(k):
            a = (2 * k - 1) / math.sqrt(k * k - m * m)
            b = math.sqrt((k - 1) ** 2 - m * m) / math.sqrt(k * k - m * m) if k - 1 > m else 0.0
            P[k, m] = a * ct * P[k - 1, m] - b * P.get((k - 2, m), 0.0)
            dP[k, m] = a * (ct * dP[k - 1, m] - st * P[k - 1, m]) - b * dP.get((k - 2, m), 0.0)
    br = bt = bp = 0.0
    for k in range(1, 14):
        q = (RE / r) ** (k + 2)
        for m in range(k + 1):
            g, h = c['g', k, m], c.get(('h', k, m), 0.0)
            cs, sn = math.cos(m * lo), math.sin(m * lo)
            br += q * (k + 1) * (g * cs + h * sn) * P[k, m]
            bt -= q * (g * cs + h * sn) * dP[k, m]
            if m:
                bp -= q * m * (h * cs - g * sn) * P[k, m] / st
    d = la - (math.pi / 2 - th)                              # geodetic minus geocentric latitude
    north, down = -bt, -br
    return north * math.cos(d) + down * math.sin(d), bp, down * math.cos(d) - north * math.sin(d)


def to_xy(lat, lon, s):
    r = 90 - s * lat
    return r * math.cos(math.radians(lon)), r * math.sin(math.radians(lon))


def from_xy(x, y, s):
    return s * (90 - math.hypot(x, y)), math.degrees(math.atan2(y, x))


def dip_pole(c, start, s):
    """Newton's method on a flat map centred on the geographic pole, so longitude causes no trouble."""
    def field(x, y):
        lat, lon = from_xy(x, y, s)
        n, e, _ = horizontal(c, lat, lon)
        lo = math.radians(lon)
        # components along the map's x and y axes
        return -s * n * math.cos(lo) - e * math.sin(lo), -s * n * math.sin(lo) + e * math.cos(lo)
    x, y = to_xy(*start, s)
    for _ in range(50):
        fx, fy = field(x, y)
        h = 1e-4
        ax, ay = field(x + h, y); bx, by = field(x, y + h)
        j = ((ax - fx) / h, (bx - fx) / h, (ay - fy) / h, (by - fy) / h)
        det = j[0] * j[3] - j[1] * j[2]
        dx, dy = (fx * j[3] - fy * j[1]) / det, (fy * j[0] - fx * j[2]) / det
        step = max(1.0, math.hypot(dx, dy) / 2)              # never jump more than 2 degrees
        x, y = x - dx / step, y - dy / step
        if math.hypot(dx, dy) < 1e-8:
            break
    lat, lon = from_xy(x, y, s)
    n, e, z = horizontal(c, lat, lon)
    assert math.hypot(n, e) < 0.01 and z * s > 40000, (lat, lon, n, e, z)
    return lat, lon


def km(p, q):
    """Distance along the surface, sphere of 6,371 km."""
    a, b = (math.radians(v) for v in (p[0], q[0]))
    dl = math.radians(p[1] - q[1])
    return 6371.0 * 2 * math.asin(math.sqrt(math.sin((a - b) / 2) ** 2 + math.cos(a) * math.cos(b) * math.sin(dl / 2) ** 2))


def main():
    rows, last = [], {'north': (70.5, -96.2), 'south': (-71.7, 148.3)}
    prev = {}
    for year in range(1900, 2031):
        c = model(year)
        g10, g11, h11 = c['g', 1, 0], c['g', 1, 1], c['h', 1, 1]
        tilt = math.degrees(math.atan2(math.hypot(g11, h11), -g10))
        gl = math.degrees(math.atan2(-h11, -g11))
        glat = math.degrees(math.atan(math.tan(math.radians(90 - tilt)) / (1 - E2)))      # geocentric to map latitude
        geomag = {'north': (glat, gl), 'south': (-glat, gl + 180 if gl <= 0 else gl - 180)}
        for pole, s in (('north', 1), ('south', -1)):
            p = dip_pole(c, last[pole], s)
            last[pole] = p
            speed = '' if pole not in prev else f'{km(p, prev[pole]):.1f}'
            prev[pole] = p
            rows.append([year, pole, f'{p[0]:.3f}', f'{p[1]:.3f}', round(km(p, (90 * s, 0))), speed,
                         f'{geomag[pole][0]:.3f}', f'{geomag[pole][1]:.3f}', 'forecast' if year > 2025 else 'model'])
    rows.sort(key=lambda r: (r[1], r[0]))
    with open(ROOT / 'data/magnetic-poles.csv', 'w', newline='') as f:
        w = csv.writer(f, lineterminator='\n')
        w.writerow(['year', 'pole', 'latitude', 'longitude', 'distance_from_geographic_pole_km', 'moved_since_last_year_km',
                    'geomagnetic_pole_latitude', 'geomagnetic_pole_longitude', 'basis'])
        w.writerows(rows)
    print(len(rows), 'rows')


main()
