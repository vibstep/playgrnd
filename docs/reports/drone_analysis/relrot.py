"""relrot.py : module. rel(tracks file, th0, th1[, calset line]) -> rotation vector (mrad) of camera 1 in camera 0,
R_c0c1 = exp(-th0) R_bc0' R_bc1 exp(th1), minus nothing: the full vector. Arrays of th give arrays."""
import sys
sys.path[:0] = [p for p in __import__('os').environ.get('SRIF_PYLIBS', '').split(':') if p]   # where numpy is, when python3 -I does not see it
import numpy as np
def exp(v):
    v = np.asarray(v, float); a = np.linalg.norm(v)
    K = np.array([[0, -v[2], v[1]], [v[2], 0, -v[0]], [-v[1], v[0], 0]])
    return np.eye(3) + K if a < 1e-12 else np.eye(3) + np.sin(a) / a * K + (1 - np.cos(a)) / a ** 2 * K @ K
def log(R):
    c = (np.trace(R) - 1) / 2; a = np.arccos(max(-1, min(1, c))); w = np.array([R[2, 1] - R[1, 2], R[0, 2] - R[2, 0], R[1, 0] - R[0, 1]])
    return w / 2 if a < 1e-9 else w * a / (2 * np.sin(a))
def factory(tracks, calset=None):
    R = []
    for ln in open(tracks):
        if ln.startswith('E ') or ln.startswith('E1 '): R.append(np.array(ln.split()[1:10], float).reshape(3, 3))
        if ln.startswith('F '): break
    if calset is not None:
        c = np.array(open(calset).readline().split(), float); R = [R[0] @ exp(c[1:4]), R[1] @ exp(c[7:10])]
    return R
def rel(R, th0, th1):
    return np.array([log(exp(-a) @ R[0].T @ R[1] @ exp(b)) for a, b in zip(np.atleast_2d(th0), np.atleast_2d(th1))]) * 1e3
