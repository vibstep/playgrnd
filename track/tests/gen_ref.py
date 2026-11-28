"""gen_ref.py : reference values of the image primitives, computed with OpenCV, for `cargo test -p srif-track`.
  <venv with OpenCV>/bin/python -I tests/gen_ref.py [lamaria raw dir] [tum-vi mav0 dir]
Copies two consecutive images of each dataset (and the other camera's image of the Aria pair) to tests/data and
writes tests/ref/*.bin (first line: dtype and shape, then the raw array). Everything here can be regenerated."""
import sys, os, shutil
import numpy as np, cv2

here = os.path.dirname(os.path.abspath(__file__))
aria = sys.argv[1] if len(sys.argv) > 1 else os.path.expanduser('~/data/lamaria/R_01_easy/raw')
tumvi = sys.argv[2] if len(sys.argv) > 2 else os.path.expanduser('~/data/tumvi/dataset-room1_512_16/mav0')
D = os.path.join(here, 'data'); R = os.path.join(here, 'ref')
os.makedirs(D, exist_ok=True); os.makedirs(R, exist_ok=True)
cv2.setNumThreads(1)


def save(name, a):
    a = np.ascontiguousarray(a)
    with open(os.path.join(R, name + '.bin'), 'wb') as f:
        f.write((str(a.dtype) + ' ' + ' '.join(str(s) for s in a.shape) + '\n').encode())
        f.write(a.tobytes())


def names(d, cam, i):
    L = sorted(os.listdir(os.path.join(d, cam, 'data')))
    return [os.path.join(d, cam, 'data', L[i]), os.path.join(d, cam, 'data', L[i + 1])]


def load(fn, tum):
    im = cv2.imread(fn, cv2.IMREAD_UNCHANGED if tum else cv2.IMREAD_GRAYSCALE)
    if im.dtype != np.uint8:
        im = (im >> 8).astype(np.uint8)
    return im


lk = dict(winSize=(21, 21), maxLevel=3, criteria=(cv2.TERM_CRITERIA_EPS | cv2.TERM_CRITERIA_COUNT, 30, .01))
rng = np.random.default_rng(1)
for tag, src, tum, cu, cv_, maxr in (('aria', names(aria, 'cam0', 600), False, 322.895555772, 240.444559956, 300),
                                     ('tumvi', names(tumvi, 'cam0', 700), True, 254.93170605935475, 256.8974428996504, 230)):
    for j, fn in enumerate(src):
        shutil.copyfile(fn, os.path.join(D, f'{tag}{j}.png'))
    raw = [load(fn, tum) for fn in src]
    save(tag + '_raw0', raw[0])
    im = [cv2.equalizeHist(r) for r in raw]
    save(tag + '_eq0', im[0]); save(tag + '_eq1', im[1])
    p = im[0]
    for l in range(1, 4):
        p = cv2.pyrDown(p); save(f'{tag}_pyr{l}', p)
    # detection mask of the tracker, with a few existing points
    old = (rng.uniform(40, 400, (12, 2))).astype(np.float32)
    mask = np.full(im[0].shape, 255, np.uint8)
    cv2.rectangle(mask, (0, 0), (im[0].shape[1] - 1, im[0].shape[0] - 1), 0, 20)
    m2 = np.zeros(im[0].shape, np.uint8); cv2.circle(m2, (int(cu), int(cv_)), int(maxr), 255, -1); mask &= m2
    for q in old:
        cv2.circle(mask, (int(q[0]), int(q[1])), 22, 0, -1)
    save(tag + '_old', old); save(tag + '_mask', mask)
    save(tag + '_eig', cv2.cornerMinEigenVal(im[0], 5, ksize=3))
    c = cv2.goodFeaturesToTrack(im[0], 100, .01, 22, mask=mask, blockSize=5, useHarrisDetector=False, k=.04)
    save(tag + '_gftt', c.reshape(-1, 2))
    c = cv2.cornerSubPix(im[0], c, (3, 3), (-1, -1), (cv2.TERM_CRITERIA_EPS + cv2.TERM_CRITERIA_MAX_ITER, 20, .01)).reshape(-1, 2)
    save(tag + '_subpix', c)
    # Lucas-Kanade: forward, backward, and with an initial guess (the anchor path)
    p1, st, _ = cv2.calcOpticalFlowPyrLK(im[0], im[1], c, None, **lk)
    p0, st2, _ = cv2.calcOpticalFlowPyrLK(im[1], im[0], p1, None, **lk)
    init = (p1 + rng.uniform(-1.5, 1.5, p1.shape)).astype(np.float32)
    save(tag + '_lk_init', init)
    pi, sti, _ = cv2.calcOpticalFlowPyrLK(im[0], im[1], c, init.copy(), flags=cv2.OPTFLOW_USE_INITIAL_FLOW, **lk)
    save(tag + '_lk_fwd', np.c_[p1, st]); save(tag + '_lk_back', np.c_[p0, st2]); save(tag + '_lk_ini', np.c_[pi, sti])
    # points near the border and on weak texture as well: a regular grid
    gx, gy = np.meshgrid(np.arange(8, im[0].shape[1], 37, dtype=np.float32), np.arange(8, im[0].shape[0], 37, dtype=np.float32))
    gp = np.stack([gx.ravel(), gy.ravel()], 1) + np.float32(.37)
    g1, gs, _ = cv2.calcOpticalFlowPyrLK(im[0], im[1], gp, None, **lk)
    save(tag + '_lk_grid', np.c_[gp, g1, gs])
    # remap with float maps
    h, w = im[0].shape
    mx = (np.stack(np.meshgrid(np.arange(w), np.arange(h)), -1)[..., 0] + rng.uniform(-30, 30, (h, w))).astype(np.float32)
    my = (np.stack(np.meshgrid(np.arange(w), np.arange(h)), -1)[..., 1] + rng.uniform(-30, 30, (h, w))).astype(np.float32)
    mx[::7, ::5] = -1; my[::7, ::5] = -1
    save(tag + '_mapx', mx); save(tag + '_mapy', my)
    save(tag + '_remap', cv2.remap(im[1], mx, my, cv2.INTER_LINEAR, borderMode=cv2.BORDER_CONSTANT, borderValue=0))
    # fundamental matrix of the tracked corners (pixel coordinates over the focal length: the test is about the algorithm)
    ok = (st.ravel() == 1) & (st2.ravel() == 1)
    u0 = ((c[ok] - [cu, cv_]) / 240.).astype(np.float64); u1 = ((p1[ok] - [cu, cv_]) / 240.).astype(np.float64)
    u1[::9] += .05      # some outliers
    F, inl = cv2.findFundamentalMat(u0, u1, cv2.FM_RANSAC, 2. / 240., .999)
    save(tag + '_f_u0', u0); save(tag + '_f_u1', u1); save(tag + '_f_F', F); save(tag + '_f_inl', inl.ravel())

# Kannala-Brandt undistortion of cv2.fisheye
K = np.array([[190.97847715128717, 0, 254.93170605935475], [0, 190.9733070521226, 256.8974428996504], [0, 0, 1.]])
Dk = np.array([0.0034823894022493434, 0.0007150348452162257, -0.0020532361418706202, 0.00020293673591811182])
pp = rng.uniform(20, 492, (500, 2)); pp[0] = [K[0, 2], K[1, 2]]
save('kb_px', pp); save('kb_un', cv2.fisheye.undistortPoints(pp.reshape(-1, 1, 2), K, Dk.reshape(4, 1)).reshape(-1, 2))
print('reference data written to', R)
