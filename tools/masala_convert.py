"""masala_convert.py <bag> <ground truth txt> <imu.yaml> <left_camera.yaml> <right_camera.yaml> <out dir> [TD=<ms>]

One recording of the FGI Masala Stereo-Visual-Inertial Dataset 2021 (George et al., Drones 2023, 7, 36; CC BY 4.0;
https://doi.org/10.23729/f4c5d2d0-eddb-40a1-89ce-601c252dab35) in the layout srif-track --tumvi and the estimator read:

  <out>/mav0/cam0/data.csv, cam1/data.csv   "t_ns,file": the time of each stereo pair (below)
        mav0/cam<k>/data/<n>.png            the images as recorded (612 x 512, 8 bit, downsampled by the authors),
                                            named by their sequence number
        mav0/imu0/data.csv                  "t_ns,wx,wy,wz,ax,ay,az" (rad/s, m/s2)
        mav0/mocap0/data.csv                "t_ns,px,py,pz,qw,qx,qy,qz": the ground truth as distributed, each pose at
                                            the time of its image
        dso/camchain.yaml, imu_config.yaml  the calibration as Kalibr writes it; kb.txt the two cameras (PHCAL)
        times.txt                           "n t_ns header_stamp_ns" per stereo pair; gnss.csv the unit's own positions,
                                            unit_attitude.csv its own attitude
                                            (all t_ns: after a whole unix second near the start, in convert.log)
        convert.log                         what was found
        flight.env                          settings of tracks.sh and run.sh for the recording (written when missing):
                                            T0, the first frame at the first ground-truth pose (the recordings
                                            start in the air); MAXR, the whole image; CAL=r0r1, the cameras'
                                            rotations as states and not their positions, which the far scene does
                                            not hold (with them the stereo baseline drifts by centimetres);
                                            NA=0.1 NG=0.1: the white noise of imu.yaml is 16 times the sensor's,
                                            and with it the scale of a flight comes out up to 7 % short and the
                                            camera rotation runs away against the accelerometer bias

Times. The stamps in the bag are the host's times of arrival: the inertial samples come in bursts, up to 40 ms late,
the images 1.5 ms late in the median and up to 13 ms. Both sensors run from the clock of the inertial unit (the
image period is 6.25 sample periods to 1e-6), so each gets the regular clock under its stamps
(flight_lib.regular_clock): sample n at t0 + n * period, no stamp earlier than its time. That leaves one unknown,
the time between the exposure and the earliest arrival of an image compared with that of a sample: TD=<ms> is
subtracted from the image times. Measured with flight_td.py on the tracks of three recordings (40_4, 60_4, 100_4,
converted with TD=0): 17.9, 18.3 and 18.2 ms, the same within 0.3 ms over the parts of a recording; the default
is 18.1. A rerun with another TD rewrites the text files only.

The ground truth has a pose for every fifth image, with the image's stamp rounded to 10 ms: each pose is given the
time of the image whose stamp is nearest.

The cameras are calibrated as pinhole with radial-tangential distortion; the tracker and the estimator have the
Kannala-Brandt model, so each camera is refitted to it over the image (flight_lib.radtan_to_kb; the distance in px
is in convert.log). Run with python3 -I; nothing of the bag is executed.
"""
import sys, os, struct, re
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import rosbag1, flight_lib as F

def ylist(text, key):
    m = re.search(key + r':\s*\[([^\]]*)\]', text, re.S)
    return [float(x) for x in m.group(1).replace('\n', ' ').split(',') if x.strip()]

def ynum(text, key):
    return float(re.search(key + r':\s*([-+0-9.eE]+)', text).group(1))

def header(b):
    seq, s, ns, n = struct.unpack_from('<IIII', b, 0)
    return seq, s * 1000000000 + ns, 16 + n

def main():
    bag, gt, iy, ly, ry, out = sys.argv[1:7]
    td = 18.1
    for a in sys.argv[7:]:
        if a.startswith('TD='): td = float(a[3:])
    log = ['TD=%g ms' % td]
    cams = []
    for y in (ly, ry):
        t = open(y).read()
        tbs = ylist(t.split('T_BS')[1], 'data'); tbs = [tbs[i * 4:i * 4 + 4] for i in range(4)]
        k = ylist(t, 'intrinsics'); d = ylist(t, 'distortion_coefficients'); res = [int(x) for x in ylist(t, 'resolution')]
        kb, rms, mx, n = F.radtan_to_kb(k[0], k[1], k[2], k[3], d, res[0], res[1])
        log.append('%s: radial-tangential -> Kannala-Brandt: rms %.3f px, largest %.3f px over %d points of the image' % (os.path.basename(y), rms, mx, n))
        cams.append({'kb': kb, 'T_cam_imu': F.inv4(tbs), 'res': res})
    t = open(iy).read()
    imu = {'an': ynum(t, 'accelerometer_noise_density'), 'aw': ynum(t, 'accelerometer_random_walk'),
           'gn': ynum(t, 'gyroscope_noise_density'), 'gw': ynum(t, 'gyroscope_random_walk'), 'rate': ynum(t, 'rate_hz')}
    os.makedirs(out, exist_ok=True)
    F.write_chain(out, cams, imu, ('/left/downsample_raw', '/right/downsample_raw'))
    m = os.path.join(out, 'mav0')
    for c in ('cam0/data', 'cam1/data', 'imu0', 'mocap0'): os.makedirs(os.path.join(m, c), exist_ok=True)
    I, C, G = [], ({}, {}), []
    for topic, typ, trec, b in rosbag1.messages(bag):
        if typ == 'sensor_msgs/Imu':
            seq, ts, o = header(b)
            v = struct.unpack_from('<37d', b, o)   # orientation 4, covariance 9, rate 3, covariance 9, acceleration 3, covariance 9
            I.append((seq, ts, v[13:16] + v[25:28], v[0:4]))
        elif typ == 'sensor_msgs/Image':
            seq, ts, o = header(b)
            h, w, n = struct.unpack_from('<III', b, o); enc = b[o + 12:o + 12 + n].decode(); o += 12 + n
            big, step, ln = struct.unpack_from('<BII', b, o); o += 9
            if enc != 'mono8' or step != w or ln != w * h: raise SystemExit('image %s %d x %d step %d: mono8 expected' % (enc, w, h, step))
            k = 0 if topic.startswith('/left') else 1
            C[k][seq] = ts
            f = os.path.join(m, 'cam%d' % k, 'data', '%06d.png' % seq)
            if not os.path.exists(f):
                F.write_png(f + '.tmp', w, h, b[o:o + ln]); os.rename(f + '.tmp', f)
        elif typ == 'sensor_msgs/NavSatFix':
            seq, ts, o = header(b)
            G.append((ts,) + struct.unpack_from('<ddd', b, o + 3))
    I.sort()
    if any(I[i + 1][0] != I[i][0] + 1 for i in range(len(I) - 1)): log.append('inertial samples: sequence numbers with gaps')
    pi, ti, di = F.regular_clock([x[0] for x in I], [x[1] for x in I])
    di.sort(); n = len(di)
    # (times are written from a whole second near the start on: the estimator prints 12 digits)
    epoch = int(ti // 1e9) * 1000000000; ti -= epoch
    log.append('times are seconds after the unix time %d' % (epoch // 1000000000))
    log.append('inertial samples: %d, period %.6f ms, arrival after the regular clock: median %.2f ms, 99 %% %.2f, largest %.2f' % (n, pi * 1e3, di[n // 2] * 1e3, di[n * 99 // 100] * 1e3, di[-1] * 1e3))
    with open(os.path.join(m, 'imu0', 'data.csv'), 'w') as f:
        f.write('#timestamp [ns],w_RS_S_x [rad s^-1],w_RS_S_y [rad s^-1],w_RS_S_z [rad s^-1],a_RS_S_x [m s^-2],a_RS_S_y [m s^-2],a_RS_S_z [m s^-2]\n')
        for seq, ts, v, q in I:
            f.write('%d,%.9f,%.9f,%.9f,%.9f,%.9f,%.9f\n' % ((round(ti + (seq - I[0][0]) * pi * 1e9),) + v))
    with open(os.path.join(out, 'unit_attitude.csv'), 'w') as f:
        f.write('#timestamp [ns],qw,qx,qy,qz: the attitude the inertial unit itself gives with each sample (sensor to local frame; not used by the estimator)\n')
        for seq, ts, v, q in I:
            f.write('%d,%.9f,%.9f,%.9f,%.9f\n' % (round(ti + (seq - I[0][0]) * pi * 1e9), q[3], q[0], q[1], q[2]))
    seqs = sorted(set(C[0]) & set(C[1]))
    pc, tc, dc = F.regular_clock(seqs, [C[0][q] for q in seqs])
    pr, tr, dr = F.regular_clock(seqs, [C[1][q] for q in seqs])
    tc -= epoch; tr -= epoch
    dc.sort(); n = len(dc)
    log.append('stereo pairs: %d (left %d, right %d images), period %.6f ms = %.6f sample periods, arrival after the regular clock: median %.2f ms, 99 %% %.2f, largest %.2f; right against left %.3f ms'
               % (n, len(C[0]), len(C[1]), pc * 1e3, pc / pi, dc[n // 2] * 1e3, dc[n * 99 // 100] * 1e3, dc[-1] * 1e3, (tr - tc) * 1e-6))
    log.append('clock of the images against the clock of the samples: an image %.3f ms after a sample (before TD)' % (((tc - ti) * 1e-6) % (pi * 1e3)))
    tim = {q: round(tc + (q - seqs[0]) * pc * 1e9 - td * 1e6) for q in seqs}
    for c in ('cam0', 'cam1'):
        with open(os.path.join(m, c, 'data.csv'), 'w') as f:
            f.write('#timestamp [ns],filename\n')
            for q in seqs: f.write('%d,%06d.png\n' % (tim[q], q))
    with open(os.path.join(out, 'times.txt'), 'w') as f:
        for q in seqs: f.write('%d %d %d\n' % (q, tim[q], C[0][q]))
    with open(os.path.join(out, 'gnss.csv'), 'w') as f:
        f.write('#timestamp [ns],latitude [deg],longitude [deg],altitude [m]\n')
        for g in G: f.write('%d,%.9f,%.9f,%.4f\n' % ((g[0] - epoch,) + g[1:]))
    # the ground truth: each pose at the time of the image whose stamp is nearest to its own
    hs = [(C[0][q], q) for q in seqs]; hs.sort(); ng = 0; far = 0.0; j = 0; step = {}
    with open(os.path.join(m, 'mocap0', 'data.csv'), 'w') as f:
        f.write('#timestamp [ns],p_RS_R_x [m],p_RS_R_y [m],p_RS_R_z [m],q_RS_w [],q_RS_x [],q_RS_y [],q_RS_z []\n')
        prev = None
        for ln in open(gt):
            p = ln.replace(',', ' ').split()
            if len(p) != 8: continue
            try: v = [float(x) for x in p]
            except ValueError: continue
            t = v[0] * 1e9
            while j + 1 < len(hs) and abs(hs[j + 1][0] - t) <= abs(hs[j][0] - t): j += 1
            far = max(far, abs(hs[j][0] - t) * 1e-6)
            if prev is not None: step[hs[j][1] - prev] = step.get(hs[j][1] - prev, 0) + 1
            prev = hs[j][1]
            f.write('%d,%.9f,%.9f,%.9f,%.12f,%.12f,%.12f,%.12f\n' % (tim[hs[j][1]], v[1], v[2], v[3], v[7], v[4], v[5], v[6])); ng += 1
    log.append('%d ground-truth poses; stamp to the nearest image stamp at most %.2f ms; images between two poses: %s' % (ng, far, ' '.join('%d (%d times)' % kv for kv in sorted(step.items()))))
    fe = os.path.join(out, 'flight.env')
    if not os.path.exists(fe) and ng:
        g0 = float(open(os.path.join(m, 'mocap0', 'data.csv')).readlines()[1].split(',')[0])
        open(fe, 'w').write('# the drone is in the air from the first image on; the ground truth starts %.1f s after it\nT0=%.1f\nMAXR=420\nCAL=r0r1\nNA=0.1\nNG=0.1\n'
                            % ((g0 - tim[seqs[0]]) * 1e-9, max(1.2, (g0 - tim[seqs[0]]) * 1e-9)))
    open(os.path.join(out, 'convert.log'), 'w').write('\n'.join(log) + '\n')
    print('\n'.join(log))

main()
