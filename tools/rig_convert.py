#!/usr/bin/env python3
"""rig_convert.py <kind> <source> <out dir> [KEY=value ...] : a stereo-inertial recording of another data set in the
layout of a flight recording (tools/paths.sh: <data>/flight/<seq>), which tracks.sh, run.sh and view.sh take as it
is: mav0/cam<k>/data.csv ("t_ns,file") and data/ (links to the images), mav0/imu0/data.csv, mav0/mocap0/data.csv
(the reference: pose of the IMU, "t_ns,p(3),q(w x y z)"), dso/camchain.yaml and dso/imu_config.yaml, kb.txt (the
Kannala-Brandt lines, PHCAL), flight.env (T0, MAXR and settings of run.sh). Times are counted from a whole second
near the start (the estimator prints 12 digits of a time). Nothing of the source is executed or changed.

  monado   <unpacked recording>/mav0  of the Monado SLAM data set (EuRoC layout; a headset), with
           CAL=<calibration.json of the headset> (Basalt's format: T_imu_cam, kb4 intrinsics, noise); the reference's
           world is levelled with the accelerometer (LEVEL=0: left as it is)
  tumrs    <unpacked dataset-seqN>    of the TUM rolling-shutter data set (cam0 global shutter, cam1 rolling shutter;
           SWAP=1: the two cameras exchanged)
  grandtour <mission dir>             of the GrandTour data set (legged robot), unpacked: data/<topic>/ (zarr),
           images/<camera>/, metadata/<topic>.yaml; CAMS=<left>,<right> (default alphasense_front_left,
           alphasense_front_right), IMU=<topic> (default alphasense_imu), GT=<topic> (default cpt7_ie_tc_odometry)
  fourseasons <unpacked recording>    of the 4Seasons data set (a car), with CAL=<folder with camchain.yaml>

KEY=value: T0=<s> (first frame after the first image, default 1.2), MAXR=<px>, NA=<f>, NG=<f>, CALSTATES=<CAL of
run.sh>, MASK=1 (masks of the vehicle's own parts, tracks.sh) written to flight.env; AN, GN, AW, GW: the inertial noise densities and walks where the source has none.
"""
import csv, json, math, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import flight_lib as fl


def quat_R(w, x, y, z):
    n = math.sqrt(w * w + x * x + y * y + z * z); w, x, y, z = w / n, x / n, y / n, z / n
    return [[1 - 2 * (y * y + z * z), 2 * (x * y - z * w), 2 * (x * z + y * w)],
            [2 * (x * y + z * w), 1 - 2 * (x * x + z * z), 2 * (y * z - x * w)],
            [2 * (x * z - y * w), 2 * (y * z + x * w), 1 - 2 * (x * x + y * y)]]


def R_quat(r):
    t = r[0][0] + r[1][1] + r[2][2]
    if t > 0:
        s = math.sqrt(t + 1) * 2; q = [s / 4, (r[2][1] - r[1][2]) / s, (r[0][2] - r[2][0]) / s, (r[1][0] - r[0][1]) / s]
    else:
        i = max(range(3), key=lambda k: r[k][k]); j, k = (i + 1) % 3, (i + 2) % 3
        s = math.sqrt(1 + r[i][i] - r[j][j] - r[k][k]) * 2
        q = [0.0] * 4; q[0] = (r[k][j] - r[j][k]) / s; q[1 + i] = s / 4; q[1 + j] = (r[j][i] + r[i][j]) / s; q[1 + k] = (r[k][i] + r[i][k]) / s
    return q if q[0] >= 0 else [-v for v in q]


def T_of(p, q_wxyz):
    r = quat_R(*q_wxyz)
    return [r[0] + [p[0]], r[1] + [p[1]], r[2] + [p[2]], [0.0, 0.0, 0.0, 1.0]]


def rows(path):
    """the data lines of a CSV file (no line that starts with #), as lists of stripped fields"""
    with open(path, newline='') as f:
        for r in csv.reader(f):
            if r and not r[0].lstrip().startswith('#'):
                yield [x.strip() for x in r]


def plain(name):
    """a file name of the source that stays inside its folder"""
    if not name or '/' in name or name in ('.', '..'):
        raise SystemExit('refused file name %r' % name)
    return name


class Out:
    def __init__(self, d):
        self.d = d
        for k in ('mav0/cam0/data', 'mav0/cam1/data', 'mav0/imu0', 'mav0/mocap0', 'dso'):
            os.makedirs(os.path.join(d, k), exist_ok=True)
        self.t_off = None

    def base(self, t_ns):
        """times are counted from the whole second before the first one given here"""
        if self.t_off is None:
            self.t_off = (t_ns // 10**9) * 10**9
        return self.t_off

    def cam(self, k, frames):
        """frames: (t_ns, absolute path of the image); the images are linked under their own names"""
        n = 0
        with open(os.path.join(self.d, 'mav0/cam%d/data.csv' % k), 'w') as f:
            f.write('#timestamp [ns],filename\n')
            for t, p in frames:
                name = plain(os.path.basename(p)); dst = os.path.join(self.d, 'mav0/cam%d/data' % k, name)
                if not os.path.lexists(dst):
                    os.symlink(p, dst)
                f.write('%d,%s\n' % (t - self.t_off, name)); n += 1
        return n

    def pairs(self):
        """the two cameras' lists must agree row by row in time and in file name (the estimator opens the second
        camera's image by the first one's name)"""
        l = [list(rows(os.path.join(self.d, 'mav0/cam%d/data.csv' % k))) for k in (0, 1)]
        bad = sum(1 for a, b in zip(l[0], l[1]) if a != b) + abs(len(l[0]) - len(l[1]))
        if bad:
            raise SystemExit('%s: %d rows of cam0/data.csv and cam1/data.csv differ in time or file name' % (self.d, bad))

    def imu(self, samples):
        """samples: (t_ns, wx, wy, wz, ax, ay, az) in rad/s and m/s2"""
        n = 0
        with open(os.path.join(self.d, 'mav0/imu0/data.csv'), 'w') as f:
            f.write('#timestamp [ns],w_RS_S_x [rad s^-1],w_RS_S_y [rad s^-1],w_RS_S_z [rad s^-1],a_RS_S_x [m s^-2],a_RS_S_y [m s^-2],a_RS_S_z [m s^-2]\n')
            for s in samples:
                f.write('%d,%s\n' % (s[0] - self.t_off, ','.join('%.9f' % v for v in s[1:7]))); n += 1
        return n

    def gt(self, poses):
        """poses: (t_ns, px, py, pz, qw, qx, qy, qz), the pose of the IMU in the reference's world"""
        n = 0
        with open(os.path.join(self.d, 'mav0/mocap0/data.csv'), 'w') as f:
            f.write('#timestamp [ns],p_RS_R_x [m],p_RS_R_y [m],p_RS_R_z [m],q_RS_w [],q_RS_x [],q_RS_y [],q_RS_z []\n')
            for s in poses:
                f.write('%d,%s,%s\n' % (s[0] - self.t_off, ','.join('%.9f' % v for v in s[1:4]), ','.join('%.12f' % v for v in s[4:8]))); n += 1
        return n

    def env(self, name, what, opt, maxr):
        self.pairs()
        with open(os.path.join(self.d, 'flight.env'), 'w') as f:
            f.write('# %s: %s (tools/rig_convert.py)\n' % (name, what))
            f.write('T0=%s\nMAXR=%s\n' % (opt.get('T0', '1.2'), opt.get('MAXR', maxr)))
            if 'CALSTATES' in opt: f.write('CAL=%s\n' % opt['CALSTATES'])
            if 'MASK' in opt: f.write('MASK=%s\n' % opt['MASK'])
            for k in ('NA', 'NG'):
                if k in opt: f.write('%s=%s\n' % (k, opt[k]))


def noise(opt, an, gn, aw, gw, rate):
    return {'an': float(opt.get('AN', an)), 'gn': float(opt.get('GN', gn)), 'aw': float(opt.get('AW', aw)), 'gw': float(opt.get('GW', gw)), 'rate': float(rate)}


def level(poses, acc):
    """the reference's poses in a world turned so that its z axis is up: the tracking system's world of a headset is
    not levelled, and the estimator's is (a yaw-only alignment and the viewer need the same vertical). Up is the mean
    over the recording of the accelerometer's reading turned into the reference's world (the accelerations of the
    motion average out)."""
    import bisect
    ta = [a[0] for a in acc]; u = [0.0, 0.0, 0.0]
    for ps in poses[::20]:
        i = min(bisect.bisect_left(ta, ps[0]), len(acc) - 1); r = quat_R(*ps[4:8]); a = acc[i][1:4]
        for k in range(3): u[k] += sum(r[k][j] * a[j] for j in range(3))
    n = math.sqrt(sum(x * x for x in u)); u = [x / n for x in u]
    # the rotation that takes u to (0, 0, 1): about the axis u x z
    ax = [u[1], -u[0], 0.0]; sn = math.hypot(ax[0], ax[1]); c = u[2]
    if sn < 1e-9:
        return poses
    k = [x / sn for x in ax]; K = [[0, -k[2], k[1]], [k[2], 0, -k[0]], [-k[1], k[0], 0]]
    K2 = [[sum(K[i][m] * K[m][j] for m in range(3)) for j in range(3)] for i in range(3)]
    L = [[(1.0 if i == j else 0.0) + sn * K[i][j] + (1 - c) * K2[i][j] for j in range(3)] for i in range(3)]
    print('reference: its world turned by %.2f deg to make z the vertical' % math.degrees(math.atan2(sn, c)))
    out = []
    for ps in poses:
        r = quat_R(*ps[4:8]); p = ps[1:4]
        r2 = [[sum(L[i][m] * r[m][j] for m in range(3)) for j in range(3)] for i in range(3)]
        out.append((ps[0],) + tuple(sum(L[i][m] * p[m] for m in range(3)) for i in range(3)) + tuple(R_quat(r2)))
    return out


def monado(src, out, opt):
    cal = json.load(open(opt['CAL']))['value0']
    cams = []
    for i in range(2):
        t, k = cal['T_imu_cam'][i], cal['intrinsics'][i]
        if k['camera_type'] != 'kb4':
            raise SystemExit('camera model %s: this converter takes kb4' % k['camera_type'])
        k = k['intrinsics']
        cams.append({'kb': [k[n] for n in ('fx', 'fy', 'cx', 'cy', 'k1', 'k2', 'k3', 'k4')],
                     'T_cam_imu': fl.inv4(T_of([t['px'], t['py'], t['pz']], [t['qw'], t['qx'], t['qy'], t['qz']])), 'res': tuple(cal['resolution'][i])})
    o = Out(out)
    lists = [[(int(r[0]), os.path.join(src, 'cam%d/data' % c, plain(r[1]))) for r in rows(os.path.join(src, 'cam%d/data.csv' % c))] for c in range(2)]
    o.base(lists[0][0][0])
    n = [o.cam(c, lists[c]) for c in range(2)]
    ni = o.imu((int(r[0]),) + tuple(float(x) for x in r[1:7]) for r in rows(os.path.join(src, 'imu0/data.csv')))
    g = os.path.join(src, 'gt/data.csv')
    ng = 0
    if os.path.isfile(g):
        poses = [(int(r[0]),) + tuple(float(x) for x in r[1:8]) for r in rows(g)]
        if opt.get('LEVEL', '1') == '1':
            poses = level(poses, [(int(r[0]),) + tuple(float(x) for x in r[4:7]) for r in rows(os.path.join(src, 'imu0/data.csv'))])
        ng = o.gt(poses)
    # (the calibration's noise figures are per root hertz; its bias figures are taken as the walks)
    fl.write_chain(out, cams, noise(opt, cal['accel_noise_std'][0], cal['gyro_noise_std'][0], cal['accel_bias_std'][0], cal['gyro_bias_std'][0], cal['imu_update_rate']))
    # (camera rotations as states, positions constant: with the positions free the filter moves the 13 cm baseline,
    # by 15 % on a slow recording, and the scale of the path with it)
    opt.setdefault('CALSTATES', 'r0r1')
    o.env(os.path.basename(out), 'a headset recording of the Monado SLAM data set', opt, int(min(cams[0]['res']) / 2 - 40))
    print('%s: %d and %d images, %d inertial samples, %d reference poses' % (out, n[0], n[1], ni, ng))


def kalibr_chain(path):
    """cam0 and cam1 of a Kalibr camchain.yaml with the equidistant model: kb, T_cam_imu, resolution"""
    txt = open(path).read()
    cams = []
    for c in ('cam0:', 'cam1:'):
        sec = txt.split(c, 1)[1].split('cam1:' if c == 'cam0:' else '\ncam2:')[0]
        if 'equidistant' not in sec:
            raise SystemExit('%s %s: not the equidistant model' % (path, c))
        def lst(key):
            s = sec.split(key + ':', 1)[1]; s = s[s.index('[') + 1:s.index(']')]
            return [float(x) for x in s.split(',')]
        tt = sec.split('T_cam_imu:', 1)[1]
        m = []
        while len(m) < 4:
            a = tt.index('['); b = tt.index(']', a); row = tt[a + 1:b]
            tt = tt[b + 1:]
            if row.strip():
                m.append([float(x) for x in row.replace('[', '').split(',')])
        r = lst('resolution')
        cams.append({'kb': lst('intrinsics') + lst('distortion_coeffs'), 'T_cam_imu': m, 'res': (int(r[0]), int(r[1]))})
    return cams


def tumrs(src, out, opt):
    cams = kalibr_chain(os.path.join(src, 'dso/camchain.yaml'))
    iy = {}
    for l in open(os.path.join(src, 'dso/imu_config.yaml')):
        l = l.split('#')[0]
        if ':' in l:
            k, v = l.split(':', 1)
            try: iy[k.strip()] = float(v)
            except ValueError: pass
    o = Out(out)
    m = os.path.join(src, 'mav0')
    lists = [[(int(r[0]), os.path.join(m, 'cam%d/data' % c, plain(r[1]))) for r in rows(os.path.join(m, 'cam%d/data.csv' % c))] for c in range(2)]
    if opt.get('SWAP') == '1':   # (SWAP=1: the rolling-shutter camera as cam0, the camera that hosts the points)
        cams.reverse(); lists.reverse()
    o.base(lists[0][0][0])
    n = [o.cam(c, lists[c]) for c in range(2)]
    ni = o.imu((int(r[0]),) + tuple(float(x) for x in r[1:7]) for r in rows(os.path.join(m, 'imu0/data.csv')))
    g = os.path.join(m, 'mocap0/data.csv')
    ng = o.gt((int(r[0]),) + tuple(float(x) for x in r[1:8]) for r in rows(g)) if os.path.isfile(g) else 0
    fl.write_chain(out, cams, noise(opt, iy['accelerometer_noise_density'], iy['gyroscope_noise_density'], iy['accelerometer_random_walk'], iy['gyroscope_random_walk'], iy.get('update_rate', 200)))
    o.env(os.path.basename(out), 'a sequence of the TUM rolling-shutter data set (cam0 global shutter, cam1 rolling shutter)', opt, int(min(cams[0]['res']) / 2))
    print('%s: %d and %d images, %d inertial samples, %d reference poses' % (out, n[0], n[1], ni, ng))


def _yaml_list(txt, key):
    """the numbers of the block list under `key:` of a simple YAML text"""
    out = []; on = False
    for l in txt.splitlines():
        t = l.strip()
        if on:
            if t.startswith('- '):
                out.append(float(t[2:])); continue
            if t: break
        on = on or t == key + ':'
    return out


def _yaml_T(txt):
    """the pose of a sensor's frame in the base frame, from the `transform:` of its metadata file (rotation w x y z,
    translation x y z). The file's transform takes base coordinates to the sensor's (the stereo pair's baseline is
    along the cameras' x axis only when read this way), so the pose is its inverse"""
    def after(block, names):
        b = txt.split(block + ':', 1)[1]
        return [float(b.split(n + ':', 1)[1].split()[0]) for n in names]
    return fl.inv4(T_of(after('translation', 'xyz'), after('rotation', 'wxyz')))


def _zarr(d):
    """a one-chunk array of a zarr group, as numpy (needs the modules numpy and numcodecs: blosc)"""
    import numpy as np, numcodecs
    m = json.load(open(os.path.join(d, '.zarray')))
    f = sorted(x for x in os.listdir(d) if not x.startswith('.'))
    if len(f) != 1:
        raise SystemExit('%s: %d chunks, this reader takes one' % (d, len(f)))
    raw = open(os.path.join(d, f[0]), 'rb').read()
    a = np.frombuffer(numcodecs.get_codec(m['compressor']).decode(raw) if m['compressor'] else raw, dtype=m['dtype'])
    return a.reshape([-1] + m['shape'][1:])[:m['shape'][0]]


def _half_png(job):
    """one image as an 8-bit grey PNG, each side divided by `div`"""
    from PIL import Image
    src, dst, div = job
    if not os.path.exists(dst):
        im = Image.open(src).convert('L')
        if div > 1: im = im.reduce(div)
        im.save(dst + '.tmp.png', compress_level=3); os.replace(dst + '.tmp.png', dst)
    return 1


def grandtour(src, out, opt):
    import numpy as np
    from multiprocessing import Pool
    cn = opt.get('CAMS', 'alphasense_front_left,alphasense_front_right').split(',')
    it, gt_t = opt.get('IMU', 'alphasense_imu'), opt.get('GT', 'cpt7_ie_tc_odometry')
    div = int(opt.get('DIV', 2))   # (DIV=<n>: the images' sides divided by n, the intrinsics with them; default 2)
    md = lambda n: open(os.path.join(src, 'metadata', n + '.yaml')).read()
    T_b_imu = _yaml_T(md(it))
    cams = []
    for c in cn:
        ci = md(c + '_caminfo')
        if 'distortion_model: equidistant' not in ci:
            raise SystemExit('%s: not the equidistant model' % c)
        K, D = _yaml_list(ci, 'K'), _yaml_list(ci, 'D')
        w, h = (int(ci.split(k + ':', 1)[1].split()[0]) for k in ('width', 'height'))
        # (a pixel centre x of the full image is at (x + 0.5) / div - 0.5 of the reduced one)
        kb = [K[0] / div, K[4] / div, (K[2] + 0.5) / div - 0.5, (K[5] + 0.5) / div - 0.5] + D[:4]
        cams.append({'kb': kb, 'T_cam_imu': fl.mul4(fl.inv4(_yaml_T(md(c))), T_b_imu), 'res': (w // div, h // div)})
    o = Out(out)
    ts = [np.round(_zarr(os.path.join(src, 'data', c, 'timestamp')) * 1e9).astype(np.int64) for c in cn]
    both = sorted(set(ts[0].tolist()) & set(ts[1].tolist()))
    o.base(both[0])
    jobs = []; n = []
    for k, c in enumerate(cn):
        idx = {int(t): i for i, t in enumerate(ts[k].tolist())}
        d = os.path.join(out, 'mav0/cam%d/data' % k); nk = 0
        with open(os.path.join(out, 'mav0/cam%d/data.csv' % k), 'w') as f:
            f.write('#timestamp [ns],filename\n')
            for t in both:
                # (the two images of a frame under one name, the common time: the estimator's photometric front
                # end opens the second camera's image by the first one's file name, and each camera counts its
                # own images, so the counters part where one camera drops an image)
                i = idx[t]; s = os.path.join(src, 'images', c, '%06d.jpeg' % i)
                jobs.append((s, os.path.join(d, '%d.png' % t), div)); f.write('%d,%d.png\n' % (t - o.t_off, t)); nk += 1
        n.append(nk)
    miss = [j[0] for j in jobs if not os.path.isfile(j[0])]
    if miss:
        raise SystemExit('%d images of the lists are not in the folder, the first: %s' % (len(miss), miss[0]))
    with Pool(int(opt.get('JOBS', 8))) as p:
        sum(p.imap_unordered(_half_png, jobs, chunksize=16))
    g = os.path.join(src, 'data', it)
    ti = np.round(_zarr(os.path.join(g, 'timestamp')) * 1e9).astype(np.int64); w = _zarr(os.path.join(g, 'ang_vel')); a = _zarr(os.path.join(g, 'lin_acc'))
    ni = o.imu((int(ti[i]),) + tuple(float(x) for x in w[i]) + tuple(float(x) for x in a[i]) for i in range(len(ti)))
    # the reference: the pose of its own body frame in its world, quaternion x y z w. Its origin is the one of the
    # frame GTFRAME (default cpt7_imu); the rotation between its body frame and the IMU is fitted from the rates (the
    # reference's orientation steps against the gyroscope), not taken from the metadata, and printed against them
    ng = 0
    g = os.path.join(src, 'data', gt_t)
    if os.path.isdir(g):
        tg = _zarr(os.path.join(g, 'timestamp')); pp = _zarr(os.path.join(g, 'pose_pos')); qq = _zarr(os.path.join(g, 'pose_orien'))
        qn = qq / np.linalg.norm(qq, axis=1)[:, None]; x, y, z, ww = qn.T
        Rw = np.stack([1 - 2 * (y * y + z * z), 2 * (x * y - z * ww), 2 * (x * z + y * ww), 2 * (x * y + z * ww), 1 - 2 * (x * x + z * z), 2 * (y * z - x * ww),
                       2 * (x * z - y * ww), 2 * (y * z + x * ww), 1 - 2 * (x * x + y * y)], axis=1).reshape(-1, 3, 3)
        st = max(1, int(round(0.05 / np.median(np.diff(tg)))))
        d = np.einsum('nji,njk->nik', Rw[:-st:st], Rw[st::st]); tt = tg[::st][:len(d) + 1]
        ax = np.stack([d[:, 2, 1] - d[:, 1, 2], d[:, 0, 2] - d[:, 2, 0], d[:, 1, 0] - d[:, 0, 1]], axis=1); sn = np.linalg.norm(ax, axis=1) / 2
        ang = np.arctan2(sn, (np.trace(d, axis1=1, axis2=2) - 1) / 2)
        wr = ax / np.maximum(2 * sn, 1e-12)[:, None] * (ang / np.diff(tt))[:, None]
        tis = ti * 1e-9; cs = np.vstack([np.zeros(3), np.cumsum(w, axis=0)])
        i0 = np.searchsorted(tis, tt[:-1]); i1 = np.searchsorted(tis, tt[1:]); ok = (i1 > i0) & (i1 < len(tis))
        gy = (cs[i1[ok]] - cs[i0[ok]]) / (i1[ok] - i0[ok])[:, None]
        U, _, Vt = np.linalg.svd(gy.T @ wr[ok]); R_ref_imu = Vt.T @ np.diag([1, 1, np.linalg.det(Vt.T @ U.T)]) @ U.T
        res = np.sqrt(np.mean(np.sum((wr[ok] - gy @ R_ref_imu.T) ** 2, axis=1)))
        T_b_ref = _yaml_T(md(opt.get('GTFRAME', 'cpt7_imu')))
        Rb_imu = np.array([r[:3] for r in T_b_imu[:3]]); Rb_ref = np.array([r[:3] for r in T_b_ref[:3]])
        dR = R_ref_imu @ (Rb_ref.T @ Rb_imu).T
        print('reference: rotation to the IMU fitted from the rates (residual %.4f rad/s rms); %.2f deg from the metadata\'s' % (res, math.degrees(math.acos(max(-1.0, min(1.0, (np.trace(dR) - 1) / 2))))))
        lever = R_ref_imu @ Rb_imu.T @ (np.array([T_b_imu[i][3] for i in range(3)]) - np.array([T_b_ref[i][3] for i in range(3)]))
        pi = pp + Rw @ lever; Ri = Rw @ R_ref_imu
        tgn = np.round(tg * 1e9).astype(np.int64)
        ng = o.gt((int(tgn[i]), float(pi[i][0]), float(pi[i][1]), float(pi[i][2])) + tuple(R_quat(Ri[i].tolist())) for i in range(len(tgn)))
    # (no noise file in the data set: the densities of the sensor's data sheet unless given, AN GN)
    fl.write_chain(out, cams, noise(opt, 1.6e-3, 2.4e-4, 2e-4, 2e-5, round(1e9 / float(np.median(np.diff(ti))))))
    o.env(os.path.basename(out), 'a mission of the GrandTour data set (%s, %s, images 1/%d)' % (', '.join(cn), it, div), opt, int(math.hypot(*cams[0]['res']) / 2) + 1)
    print('%s: %d and %d images, %d inertial samples, %d reference poses' % (out, n[0], n[1], ni, ng))


def fourseasons(src, out, opt):
    """<src>: the unpacked archives of one recording (distorted_images/cam0, cam1 with <t_ns>.png, imu.txt,
    GNSSPoses.txt, Transformations.txt); CAL=<folder of the calibration archive> (camchain.yaml)"""
    cams = kalibr_chain(os.path.join(opt['CAL'], 'camchain.yaml'))
    o = Out(out)
    lists = []
    for c in range(2):
        d = os.path.join(src, 'distorted_images', 'cam%d' % c)
        lists.append(sorted((int(n[:-4]), os.path.join(d, plain(n))) for n in os.listdir(d) if n.endswith('.png') and n[:-4].isdigit()))
    both = set(t for t, _ in lists[0]) & set(t for t, _ in lists[1])
    lists = [[f for f in l if f[0] in both] for l in lists]
    o.base(lists[0][0][0])
    n = [o.cam(c, lists[c]) for c in range(2)]
    def samples():
        for l in open(os.path.join(src, 'imu.txt')):
            f = l.split()
            if len(f) >= 7 and not l.startswith('#'):
                yield (int(f[0]),) + tuple(float(x) for x in f[1:7])
    ni = o.imu(samples())
    # the reference: GNSSPoses.txt, the pose of camera 0 at the key frames in a world whose unit is `scale` metres
    # (t_ns, position, quaternion x y z w, scale, quality); here the pose of the IMU in metres
    ng = 0
    g = os.path.join(src, 'GNSSPoses.txt')
    if os.path.isfile(g):
        T_cam_imu = cams[0]['T_cam_imu']
        def poses():
            for r in rows(g):
                sc = float(r[8])
                T = T_of([sc * float(x) for x in r[1:4]], [float(r[7]), float(r[4]), float(r[5]), float(r[6])])
                T = fl.mul4(T, T_cam_imu)
                yield (int(r[0]), T[0][3], T[1][3], T[2][3]) + tuple(R_quat([q[:3] for q in T[:3]]))
        ng = o.gt(poses())
    # (no noise file in the data set: ten times the densities of the sensor's data sheet unless given, AN GN)
    ts = [t for t, _ in zip((int(l.split()[0]) for l in open(os.path.join(src, 'imu.txt')) if l[:1].isdigit()), range(2000))]
    fl.write_chain(out, cams, noise(opt, 2.3e-3, 3.5e-4, 2e-4, 2e-5, round(1e9 * (len(ts) - 1) / (ts[-1] - ts[0]))))
    opt.setdefault('MASK', '1')   # (the bonnet fills the bottom fifth of the images)
    o.env(os.path.basename(out), 'a drive of the 4Seasons data set (distorted images)', opt, int(math.hypot(*cams[0]['res']) / 2) + 1)
    print('%s: %d and %d images, %d inertial samples, %d reference poses' % (out, n[0], n[1], ni, ng))


def main():
    if len(sys.argv) < 4 or sys.argv[1] not in KINDS:
        print(__doc__); sys.exit(2)
    opt = dict(a.split('=', 1) for a in sys.argv[4:])
    KINDS[sys.argv[1]](os.path.abspath(sys.argv[2]), os.path.abspath(sys.argv[3]), opt)


KINDS = {'monado': monado, 'tumrs': tumrs, 'grandtour': grandtour, 'fourseasons': fourseasons}
if __name__ == '__main__':
    main()
