# tstd.py <unpacked UZH-FPV sequence (with img/image_<cam>_<k>.png)> <out prefix> <first k> <last k> <step> : per pixel the sd and the mean
# over time of a stack of images of each camera; written as <out>_sd<cam>.png (sd times 4), _mean<cam>.png and .npy (needs PIL)
import sys, os
sys.path[:0] = [p for p in __import__('os').environ.get('SRIF_PYLIBS', '').split(':') if p]   # where numpy is, when python3 -I does not see it
import numpy as np
from PIL import Image
raw, out, a, b, step = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
for c in (0, 1):
    st = []
    for k in range(a, b, step):
        p = f'{raw}/img/image_{c}_{k}.png'
        if os.path.exists(p):
            st.append(np.asarray(Image.open(p), dtype=np.float32))
    st = np.stack(st)
    sd, mn = st.std(0), st.mean(0)
    # mean abs gradient over time (texture) too
    print(c, len(st), 'sd percentiles', np.percentile(sd, [1, 5, 25, 50, 75]))
    Image.fromarray(np.clip(sd * 4, 0, 255).astype(np.uint8)).save(f'{out}_sd{c}.png')
    Image.fromarray(mn.astype(np.uint8)).save(f'{out}_mean{c}.png')
    np.save(f'{out}_sd{c}.npy', sd); np.save(f'{out}_mean{c}.npy', mn)
