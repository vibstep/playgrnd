"""flight_lib.py : what the converters of the flight data sets share (standard library only).

  write_png(path, w, h, gray bytes)       an 8-bit grey PNG
  radtan_to_kb(fx, fy, cx, cy, d, w, h)   the Kannala-Brandt model (fx fy cx cy k1..k4) nearest to a pinhole camera with
                                          radial-tangential distortion d = k1 k2 p1 p2 [k3] over the image; with the
                                          rms and the largest distance in px
  regular_clock(seq, stamps_ns)           the regular clock under stamps that are arrival times: period and the time
                                          of seq 0 of the line that no stamp is earlier than, with the delays
  inv4, mul4                              4 x 4 rigid transforms as lists of rows
  write_chain(dir, cams, imu)             dso/camchain.yaml, dso/imu_config.yaml, kb.txt as srif-track --tumvi and the
                                          estimator (PHCAL) read them
"""
import math, os, struct, zlib

def write_png(path, w, h, gray, level=3):
    assert len(gray) == w * h
    raw = bytearray((w + 1) * h)
    for y in range(h):
        raw[y * (w + 1) + 1:(y + 1) * (w + 1)] = gray[y * w:(y + 1) * w]
    def chunk(t, d):
        return struct.pack('>I', len(d)) + t + d + struct.pack('>I', zlib.crc32(t + d) & 0xffffffff)
    with open(path, 'wb') as f:
        f.write(b'\x89PNG\r\n\x1a\n' + chunk(b'IHDR', struct.pack('>IIBBBBB', w, h, 8, 0, 0, 0, 0)) + chunk(b'IDAT', zlib.compress(bytes(raw), level)) + chunk(b'IEND', b''))

def radtan_project(k, d, x, y):
    k3 = d[4] if len(d) > 4 else 0.0
    r2 = x * x + y * y
    g = 1 + d[0] * r2 + d[1] * r2 * r2 + k3 * r2 ** 3
    return (k[0] * (x * g + 2 * d[2] * x * y + d[3] * (r2 + 2 * x * x)) + k[2],
            k[1] * (y * g + d[2] * (r2 + 2 * y * y) + 2 * d[3] * x * y) + k[3])

def radtan_unproject(k, d, u, v):
    xd, yd = (u - k[0 + 2]) / k[0], (v - k[3]) / k[1]
    x, y = xd, yd
    k3 = d[4] if len(d) > 4 else 0.0
    for _ in range(50):
        r2 = x * x + y * y
        g = 1 + d[0] * r2 + d[1] * r2 * r2 + k3 * r2 ** 3
        x = (xd - 2 * d[2] * x * y - d[3] * (r2 + 2 * x * x)) / g
        y = (yd - d[2] * (r2 + 2 * y * y) - 2 * d[3] * x * y) / g
    return x, y

def kb_project(p, x, y):
    r = math.hypot(x, y)
    if r < 1e-12: return p[2], p[3]
    th = math.atan(r); t2 = th * th
    s = th * (1 + t2 * (p[4] + t2 * (p[5] + t2 * (p[6] + t2 * p[7])))) / r
    return p[0] * s * x + p[2], p[1] * s * y + p[3]

def _solve(a, b):
    n = len(b); m = [row[:] + [b[i]] for i, row in enumerate(a)]
    for i in range(n):
        p = max(range(i, n), key=lambda r: abs(m[r][i])); m[i], m[p] = m[p], m[i]
        for r in range(i + 1, n):
            f = m[r][i] / m[i][i]
            for c in range(i, n + 1): m[r][c] -= f * m[i][c]
    x = [0.0] * n
    for i in reversed(range(n)):
        x[i] = (m[i][n] - sum(m[i][c] * x[c] for c in range(i + 1, n))) / m[i][i]
    return x

def radtan_to_kb(fx, fy, cx, cy, d, w, h, step=12):
    k = [fx, fy, cx, cy]
    pts = []
    for iv in range(0, h + 1, step):
        for iu in range(0, w + 1, step):
            u, v = min(iu, w - 1), min(iv, h - 1)
            x, y = radtan_unproject(k, d, u, v)
            uu, vv = radtan_project(k, d, x, y)
            if abs(uu - u) + abs(vv - v) < 1e-6: pts.append((x, y, u, v))
    p = [fx, fy, cx, cy, 0.0, 0.0, 0.0, 0.0]
    def res(q):
        out = []
        for x, y, u, v in pts:
            a, b = kb_project(q, x, y); out += [a - u, b - v]
        return out
    sc = [1.0, 1.0, 1.0, 1.0, 1e-2, 1e-2, 1e-2, 1e-2]
    for _ in range(12):
        r0 = res(p); jac = []
        for j in range(8):
            q = p[:]; e = 1e-6 * sc[j]; q[j] += e
            rj = res(q); jac.append([(a - b) / e * sc[j] for a, b in zip(rj, r0)])
        a = [[sum(x * y for x, y in zip(jac[i], jac[j])) for j in range(8)] for i in range(8)]
        for i in range(8): a[i][i] *= 1 + 1e-9
        g = [-sum(x * y for x, y in zip(jac[i], r0)) for i in range(8)]
        dx = _solve(a, g)
        p = [pi + s * di for pi, s, di in zip(p, sc, dx)]
    r = res(p)
    rms = math.sqrt(sum(x * x for x in r) / (len(r) / 2))
    mx = max(math.hypot(r[i], r[i + 1]) for i in range(0, len(r), 2))
    return p, rms, mx, len(pts)

def regular_clock(seq, stamps):
    """A sensor that samples at a constant rate, stamped by the host when a sample arrives: stamp = true time + a
    delay >= some smallest delay. Returns (period s, t of seq[0] as ns (float), delays in s above the line)."""
    n = len(seq); t0 = stamps[0]
    x = [float(q - seq[0]) for q in seq]; y = [(t - t0) * 1e-9 for t in stamps]
    def ls(idx):
        m = len(idx); sx = sum(x[i] for i in idx); sy = sum(y[i] for i in idx)
        sxx = sum(x[i] * x[i] for i in idx); sxy = sum(x[i] * y[i] for i in idx)
        return (m * sxy - sx * sy) / (m * sxx - sx * sx)
    b = ls(range(n))
    for _ in range(5):   # the slope from the stamps within 0.5 ms of the earliest ones
        r = [y[i] - b * x[i] for i in range(n)]; lo = min(r)
        b = ls([i for i in range(n) if r[i] - lo < 0.0005])
    r = [y[i] - b * x[i] for i in range(n)]; lo = min(r)
    return b, t0 + lo * 1e9, [v - lo for v in r]

def mul4(a, b):
    return [[sum(a[i][k] * b[k][j] for k in range(4)) for j in range(4)] for i in range(4)]

def inv4(t):
    r = [[t[j][i] for j in range(3)] for i in range(3)]
    p = [-sum(r[i][j] * t[j][3] for j in range(3)) for i in range(3)]
    return [r[0] + [p[0]], r[1] + [p[1]], r[2] + [p[2]], [0.0, 0.0, 0.0, 1.0]]

def _rows(t):
    return ''.join('  - [%s]\n' % ', '.join(repr(float(x)) for x in row) for row in t)

def write_chain(d, cams, imu, topics=('cam0', 'cam1')):
    """cams: per camera {'kb': 8 numbers, 'T_cam_imu': 4x4, 'res': (w, h)}; imu: {'an', 'aw', 'gn', 'gw', 'rate'}"""
    os.makedirs(os.path.join(d, 'dso'), exist_ok=True)
    s = ''
    for i, c in enumerate(cams):
        s += 'cam%d:\n  T_cam_imu:\n%s' % (i, _rows(c['T_cam_imu']))
        if i > 0: s += '  T_cn_cnm1:\n%s' % _rows(mul4(c['T_cam_imu'], inv4(cams[i - 1]['T_cam_imu'])))
        s += '  cam_overlaps: [%d]\n  camera_model: pinhole\n  distortion_coeffs: [%s]\n  distortion_model: equidistant\n' % (1 - i if len(cams) > 1 else 0, ', '.join(repr(x) for x in c['kb'][4:]))
        s += '  intrinsics: [%s]\n  resolution: [%d, %d]\n  rostopic: %s\n  timeshift_cam_imu: 0.0\n' % (', '.join(repr(x) for x in c['kb'][:4]), c['res'][0], c['res'][1], topics[i])
    open(os.path.join(d, 'dso', 'camchain.yaml'), 'w').write(s)
    open(os.path.join(d, 'dso', 'imu_config.yaml'), 'w').write(
        '  accelerometer_noise_density: %r\n  accelerometer_random_walk: %r\n  gyroscope_noise_density: %r\n  gyroscope_random_walk: %r\n  model: calibrated\n  time_offset: 0.0\n  update_rate: %r\n'
        % (imu['an'], imu['aw'], imu['gn'], imu['gw'], imu['rate']))
    open(os.path.join(d, 'kb.txt'), 'w').write(''.join(' '.join(repr(x) for x in c['kb']) + '\n' for c in cams))
