"""imu_psd.py <imu csv> <t0> <t1> : amplitude spectral density of the accelerometer (m/s^2/sqrt(Hz)) and gyroscope
(rad/s/sqrt(Hz)) axes between t0 and t1, by frequency band (Welch, 8 s segments, detrended)."""
import sys
sys.path[:0] = [p for p in __import__('os').environ.get('SRIF_PYLIBS', '').split(':') if p]   # where numpy is, when python3 -I does not see it
import numpy as np
u = np.loadtxt(sys.argv[1], delimiter=',', comments='#'); t = u[:, 0] * 1e-9; a0, a1 = float(sys.argv[2]), float(sys.argv[3])
m = (t >= a0) & (t <= a1); x = u[m, 1:7]; fs = 1 / np.median(np.diff(t[m])); n = int(8 * fs); w = np.hanning(n)
P = np.zeros((n // 2 + 1, 6)); k = 0
for s in range(0, len(x) - n + 1, n // 2):
    seg = x[s:s + n]; tt = np.arange(n)
    seg = seg - np.array([np.polyval(np.polyfit(tt, seg[:, j], 1), tt) for j in range(6)]).T
    P += np.abs(np.fft.rfft(seg * w[:, None], axis=0)) ** 2; k += 1
P = 2 * P / (k * fs * (w ** 2).sum()); f = np.fft.rfftfreq(n, 1 / fs)
print('%.0f Hz, %d segments; per-sample sd accel %s gyro %s' % (fs, k, np.round(x[:, 3:].std(axis=0), 3), np.round(x[:, :3].std(axis=0), 4)))
print('band (Hz)    accel x      y      z  (m/s2/rtHz) | gyro x       y       z  (rad/s/rtHz)')
for lo, hi in ((0.12, 0.5), (0.5, 1), (1, 2), (2, 5), (5, 10), (10, 20), (20, 35), (35, 50)):
    b = (f >= lo) & (f < hi); d = np.sqrt(P[b].mean(axis=0))
    print('%4.1f-%4.1f   %7.4f %7.4f %7.4f              | %7.5f %7.5f %7.5f' % (lo, hi, d[3], d[4], d[5], d[0], d[1], d[2]))
