#!/usr/bin/env python3
"""kitti_prep.py <date folder> <drive> <out folder> : one drive of the KITTI raw data in EuRoC layout.

Input (the "unsynced + unrectified" data of the KITTI raw dataset, as its archives unpack):
    <date folder>/calib_cam_to_cam.txt, calib_imu_to_velo.txt, calib_velo_to_cam.txt
    <date folder>/<date>_drive_<drive>_extract/image_00, image_01   the two grey cameras (10 Hz, not rectified)
    <date folder>/<date>_drive_<drive>_extract/oxts                 the inertial and satellite unit (100 Hz)
Only this data has the inertial samples at 100 Hz; the "synced + rectified" archives hold one sample per image.

Output, <out folder>/mav0 (what srif/tracks.sh and srif/run.sh read for a recording in <data>/euroc/<name>):
    cam0/data.csv, cam0/data/<t_ns>.png   links to the images of image_00; cam1 the same for image_01
    cam<k>/sensor.yaml                    pinhole model with radial-tangential distortion (k1 k2 p1 p2 k3) and the
                                          pose of the camera in the frame of the inertial unit (T_BS)
    imu0/data.csv, imu0/sensor.yaml       angular rate and specific force in the unit's frame (x forward, y left, z up)
    state_groundtruth_estimate0/data.csv  the unit's own position and attitude (satellite + inertial), in a local
                                          frame with z up: for srif-eval and for the viewer (--gt)

Frames of one camera without a partner in the other within 5 ms are left out, and so are frames outside the time
covered by the inertial samples. Samples whose time does not grow are left out (the files have a few).
Nothing but the Python standard library is used.
"""
import datetime
import math
import os
import sys


def stamps(path):
    """timestamps.txt: one 'YYYY-MM-DD hh:mm:ss.fffffffff' per line -> nanoseconds (None for an unreadable line)"""
    out = []
    for line in open(path):
        line = line.strip()
        try:
            day, clock = line.split()
            whole, frac = clock.split('.')
            t = datetime.datetime.strptime(day + ' ' + whole, '%Y-%m-%d %H:%M:%S').replace(tzinfo=datetime.timezone.utc)
            out.append(int(t.timestamp()) * 1000000000 + int((frac + '000000000')[:9]))
        except ValueError:
            out.append(None)
    return out


def calib(path):
    d = {}
    for line in open(path):
        if ':' in line:
            k, v = line.split(':', 1)
            try:
                d[k.strip()] = [float(x) for x in v.split()]
            except ValueError:
                pass
    return d


def mat(r, t):
    return [r[0:3] + [t[0]], r[3:6] + [t[1]], r[6:9] + [t[2]], [0.0, 0.0, 0.0, 1.0]]


def mul(a, b):
    return [[sum(a[i][k] * b[k][j] for k in range(4)) for j in range(4)] for i in range(4)]


def inv(a):
    r = [[a[j][i] for j in range(3)] for i in range(3)]
    t = [-sum(r[i][k] * a[k][3] for k in range(3)) for i in range(3)]
    return [r[0] + [t[0]], r[1] + [t[1]], r[2] + [t[2]], [0.0, 0.0, 0.0, 1.0]]


def quat(r):
    """rotation matrix (rows) -> w x y z"""
    tr = r[0][0] + r[1][1] + r[2][2]
    if tr > 0:
        s = math.sqrt(tr + 1.0) * 2
        q = [0.25 * s, (r[2][1] - r[1][2]) / s, (r[0][2] - r[2][0]) / s, (r[1][0] - r[0][1]) / s]
    elif r[0][0] > r[1][1] and r[0][0] > r[2][2]:
        s = math.sqrt(1.0 + r[0][0] - r[1][1] - r[2][2]) * 2
        q = [(r[2][1] - r[1][2]) / s, 0.25 * s, (r[0][1] + r[1][0]) / s, (r[0][2] + r[2][0]) / s]
    elif r[1][1] > r[2][2]:
        s = math.sqrt(1.0 + r[1][1] - r[0][0] - r[2][2]) * 2
        q = [(r[0][2] - r[2][0]) / s, (r[0][1] + r[1][0]) / s, 0.25 * s, (r[1][2] + r[2][1]) / s]
    else:
        s = math.sqrt(1.0 + r[2][2] - r[0][0] - r[1][1]) * 2
        q = [(r[1][0] - r[0][1]) / s, (r[0][2] + r[2][0]) / s, (r[1][2] + r[2][1]) / s, 0.25 * s]
    return q


def rpy(roll, pitch, yaw):
    """the unit's attitude: body (x forward, y left, z up) -> local frame (x east, y north, z up)"""
    cr, sr, cp, sp, cy, sy = math.cos(roll), math.sin(roll), math.cos(pitch), math.sin(pitch), math.cos(yaw), math.sin(yaw)
    return [[cy * cp, cy * sp * sr - sy * cr, cy * sp * cr + sy * sr],
            [sy * cp, sy * sp * sr + cy * cr, sy * sp * cr - cy * sr],
            [-sp, cp * sr, cp * cr]]


def main():
    if len(sys.argv) != 4:
        sys.exit(__doc__)
    date_dir, drive, out = sys.argv[1].rstrip('/'), sys.argv[2], sys.argv[3].rstrip('/')
    date = os.path.basename(date_dir)
    src = '%s/%s_drive_%s_extract' % (date_dir, date, drive)
    if not os.path.isdir(src + '/oxts/data'):
        sys.exit('%s: no oxts/data (the unsynced + unrectified archive of the drive is needed)' % src)
    cc = calib(date_dir + '/calib_cam_to_cam.txt')
    iv = calib(date_dir + '/calib_imu_to_velo.txt')
    vc = calib(date_dir + '/calib_velo_to_cam.txt')
    # camera 0 <- velodyne <- inertial unit; camera 1 <- camera 0 (R_01, T_01 of the camera calibration)
    t_c0_i = mul(mat(vc['R'], vc['T']), mat(iv['R'], iv['T']))
    t_c_i = [t_c0_i, mul(mat(cc['R_01'], cc['T_01']), t_c0_i)]
    mav = out + '/mav0'

    # the inertial samples
    ts = stamps(src + '/oxts/timestamps.txt')
    os.makedirs(mav + '/imu0', exist_ok=True)
    os.makedirs(mav + '/state_groundtruth_estimate0', exist_ok=True)
    imu, gt, last, skipped, origin = [], [], -1, 0, None
    er = 6378137.0
    for i, t in enumerate(ts):
        f = '%s/oxts/data/%010d.txt' % (src, i)
        if t is None or t <= last or not os.path.isfile(f):
            skipped += 1
            continue
        v = [float(x) for x in open(f).read().split()]
        if len(v) < 20:
            skipped += 1
            continue
        last = t
        imu.append((t, v[17], v[18], v[19], v[11], v[12], v[13]))
        # the unit's position by the Mercator projection the dataset's tools use, from the first sample
        lat, lon, alt = v[0], v[1], v[2]
        if origin is None:
            scale = math.cos(lat * math.pi / 180.0)
            origin = (scale, scale * lon * math.pi * er / 180.0, scale * er * math.log(math.tan((90.0 + lat) * math.pi / 360.0)), alt)
        scale = origin[0]
        x = scale * lon * math.pi * er / 180.0 - origin[1]
        y = scale * er * math.log(math.tan((90.0 + lat) * math.pi / 360.0)) - origin[2]
        gt.append((t, x, y, alt - origin[3], quat(rpy(v[3], v[4], v[5]))))
    if len(imu) < 100:
        sys.exit('%s: %d inertial samples' % (src, len(imu)))
    with open(mav + '/imu0/data.csv', 'w') as f:
        f.write('#timestamp [ns],w_RS_S_x [rad s^-1],w_RS_S_y [rad s^-1],w_RS_S_z [rad s^-1],a_RS_S_x [m s^-2],a_RS_S_y [m s^-2],a_RS_S_z [m s^-2]\n')
        for s in imu:
            f.write('%d,%.9f,%.9f,%.9f,%.9f,%.9f,%.9f\n' % s)
    rate = (len(imu) - 1) / ((imu[-1][0] - imu[0][0]) * 1e-9)
    with open(mav + '/imu0/sensor.yaml', 'w') as f:
        # (the unit's own noise is far lower; these values also stand for what the files' rounding and the car's
        # vibration add, and are a first guess)
        f.write('sensor_type: imu\ncomment: inertial and satellite unit of the KITTI car\nT_BS:\n  cols: 4\n  rows: 4\n'
                '  data: [1.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 1.0]\n'
                'rate_hz: %.0f\ngyroscope_noise_density: 1.0e-03\ngyroscope_random_walk: 1.0e-05\n'
                'accelerometer_noise_density: 2.0e-02\naccelerometer_random_walk: 1.0e-03\n' % rate)
    with open(mav + '/state_groundtruth_estimate0/data.csv', 'w') as f:
        f.write('#timestamp [ns], p_RS_R_x [m], p_RS_R_y [m], p_RS_R_z [m], q_RS_w [], q_RS_x [], q_RS_y [], q_RS_z []\n')
        for t, x, y, z, q in gt:
            f.write('%d,%.4f,%.4f,%.4f,%.8f,%.8f,%.8f,%.8f\n' % (t, x, y, z, q[0], q[1], q[2], q[3]))

    # the images: pairs of the two cameras, named by the time of camera 0
    t0, t1 = stamps(src + '/image_00/timestamps.txt'), stamps(src + '/image_01/timestamps.txt')
    pairs = []
    for i, t in enumerate(t0):
        if t is None or i >= len(t1) or t1[i] is None or abs(t1[i] - t) > 5000000:
            continue
        if t < imu[0][0] or t > imu[-1][0] or (pairs and t <= pairs[-1][0]):
            continue
        if os.path.isfile('%s/image_00/data/%010d.png' % (src, i)) and os.path.isfile('%s/image_01/data/%010d.png' % (src, i)):
            pairs.append((t, i))
    for c in (0, 1):
        d = '%s/cam%d' % (mav, c)
        os.makedirs(d + '/data', exist_ok=True)
        for name in os.listdir(d + '/data'):
            os.unlink(d + '/data/' + name)
        with open(d + '/data.csv', 'w') as f:
            f.write('#timestamp [ns],filename\n')
            for t, i in pairs:
                f.write('%d,%d.png\n' % (t, t))
                os.symlink(os.path.abspath('%s/image_%02d/data/%010d.png' % (src, c, i)), '%s/data/%d.png' % (d, t))
        k, dd, sz = cc['K_%02d' % c], cc['D_%02d' % c], cc['S_%02d' % c]
        t_b_s = inv(t_c_i[c])
        with open(d + '/sensor.yaml', 'w') as f:
            f.write('sensor_type: camera\ncomment: KITTI grey camera %d (not rectified)\nT_BS:\n  cols: 4\n  rows: 4\n  data: [%s]\n'
                    % (c, ', '.join('%.12g' % x for row in t_b_s for x in row)))
            f.write('rate_hz: 10\nresolution: [%d, %d]\ncamera_model: pinhole\nintrinsics: [%.9g, %.9g, %.9g, %.9g]\n'
                    % (sz[0], sz[1], k[0], k[4], k[2], k[5]))
            f.write('distortion_model: radial-tangential\ndistortion_coefficients: [%.9g, %.9g, %.9g, %.9g, %.9g]\n'
                    % (dd[0], dd[1], dd[2], dd[3], dd[4]))
    print('%s drive %s: %d image pairs over %.1f s, %d inertial samples at %.1f Hz (%d left out), path %.0f m -> %s'
          % (date, drive, len(pairs), (pairs[-1][0] - pairs[0][0]) * 1e-9 if pairs else 0.0, len(imu), rate, skipped,
             sum(math.hypot(gt[i][1] - gt[i - 1][1], gt[i][2] - gt[i - 1][2]) for i in range(1, len(gt))), mav))


if __name__ == '__main__':
    main()
