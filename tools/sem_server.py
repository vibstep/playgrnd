#!/usr/bin/env python3
# sem_server.py : the label-map server of the estimator's live label maps (SEMLIVE, core/src/photo/sem.rs).
#
# A long-running process: it reads requests on stdin and writes label maps on stdout (binary, little-endian);
# messages go to stderr. Run it with `python -I`.
#
# Environment
#   SEM_MODEL     the ONNX file of the image encoder (below); required
#   SEM_HEAD      the .npz file of the linear head (below); required
#   SEM_PROVIDER  cpu: run on the CPU even when onnxruntime has the CUDA provider (default: CUDA when available)
#   SEMPMIN       least mean probability of a cell's class (default 0.5; below it the cell is class 0)
# A missing or unreadable model file: a message on stderr, exit code 1.
#
# Protocol
#   start   the model is loaded and one inference is run (warm-up); then the header line of the label-map file format
#           `SEMMASK1 <cell> <W> <H> <ncam>\n` = `SEMMASK1 8 80 60 2\n` is written: the server is ready.
#   request u64 time_ns, u8 camera, u16 width, u16 height, then width * height bytes: the raw 8-bit image, row-major,
#           in the sensor's raw orientation (as the estimator's front end has it; 640 x 480 only).
#   reply   one record exactly as in the label-map file: u64 time_ns, u8 camera (both as in the request), W * H class
#           ids (u8, row-major; cell (i, j) covers raw pixels x in [8 j, 8 j + 8), y in [8 i, 8 i + 8)); flushed.
#   end     EOF on stdin (between requests): exit code 0. A request cut short or an image of another size: a message,
#           exit code 2.
#
# Processing (per image)
#   raw 480 x 640 -> upright (rotated 90 degrees clockwise: 640 x 480) -> padded with black columns to 640 x 640 ->
#   bilinear resize to 784 x 784, three equal channels, ImageNet normalization -> image encoder: patch tokens
#   (56 x 56 x 1024) -> linear head (150 ADE20K classes) -> softmax -> probabilities of the coarse classes (sum of
#   their ADE20K classes; 0 other, 1 sky, 2 person, 3 animal, 4 vehicle, 5 vegetation, 6 water) -> bilinear resize of
#   each class's map to 640 x 640, the padding cropped, rotated back to the raw orientation -> mean over cells of 8 x 8
#   px (80 x 60 cells) -> per cell the most probable coarse class if its mean probability is at least SEMPMIN, else 0;
#   cells whose centre lies more than 300 px from the image centre (the dark rim of the fisheye image) are 0.
#
# The two model files
#   SEM_MODEL  the public DINOv2 ViT-L/14 backbone, exported to ONNX at a fixed input of 1 x 3 x 784 x 784 (float32,
#              ImageNet-normalized by this server; the graph does not normalize) with float16 weights; output: the
#              normalized patch tokens (x_norm_patchtokens), 1 x 3136 x 1024 (a 56 x 56 grid).
#   SEM_HEAD   the public DINOv2 linear segmentation head for ADE20K (dinov2_vitl14_ade20k_linear_head.pth of the
#              DINOv2 release), with its batch normalization folded into the linear layer: logits = A x + c, keys
#              A (150 x 1024, float32), c (150, float32), names (the 150 class names), cmap (150, int: the coarse
#              class of each ADE20K class: sky -> 1; person -> 2; animal -> 3; car, bus, truck, van, boat, ship,
#              airplane, minibike, bicycle -> 4; tree, grass, plant, flower, palm -> 5; water, sea, river, lake,
#              waterfall, fountain, swimming pool -> 6; all others 0).
# Dependencies: numpy, onnxruntime (onnxruntime-gpu for CUDA), Pillow.
import os
import struct
import sys
import time

REQ = struct.Struct("<QBHH")
CELL, CW, CH = 8, 80, 60
RAW_W, RAW_H = 640, 480


def fail(msg, code=1):
    sys.stderr.write("sem_server: %s\n" % msg)
    sys.stderr.flush()
    sys.exit(code)


def read_exact(f, n):
    """n bytes from f; b'' at EOF before the first byte; None when EOF comes in the middle"""
    b = bytearray()
    while len(b) < n:
        k = f.read(n - len(b))
        if not k:
            return bytes(b) if not b else None
        b += k
    return bytes(b)


def main():
    out = sys.stdout.buffer
    sys.stdout = sys.stderr  # (nothing but records on the protocol stream)
    inp = sys.stdin.buffer
    model, head = os.environ.get("SEM_MODEL", ""), os.environ.get("SEM_HEAD", "")
    for name, p in (("SEM_MODEL", model), ("SEM_HEAD", head)):
        if not p:
            fail("%s is not set (the %s file)" % (name, "ONNX model" if name == "SEM_MODEL" else "head .npz"))
        if not os.path.isfile(p):
            fail("%s=%s: no such file" % (name, p))
    try:
        import numpy as np
        import onnxruntime as ort
        from PIL import Image
    except ImportError as e:
        fail("missing dependency: %s" % e)
    try:
        hd = np.load(head)
        A, c, cmap = hd["A"], hd["c"], hd["cmap"]
    except Exception as e:
        fail("SEM_HEAD=%s: cannot read the head: %s" % (head, e))
    nk = A.shape[0]
    G = np.zeros((7, nk), np.float32)
    G[cmap, np.arange(nk)] = 1.0
    prov = ["CPUExecutionProvider"]
    if os.environ.get("SEM_PROVIDER", "").lower() != "cpu" and "CUDAExecutionProvider" in ort.get_available_providers():
        prov = ["CUDAExecutionProvider", "CPUExecutionProvider"]
    so = ort.SessionOptions()
    so.log_severity_level = 3
    try:
        sess = ort.InferenceSession(model, so, providers=prov)
    except Exception as e:
        fail("SEM_MODEL=%s: cannot load the model: %s" % (model, e))
    MEAN = np.array([0.485, 0.456, 0.406], np.float32)[:, None, None]
    STD = np.array([0.229, 0.224, 0.225], np.float32)[:, None, None]
    PMIN = float(os.environ.get("SEMPMIN", "0.5"))
    _cy, _cx = np.mgrid[0:CH, 0:CW]
    OUTSIDE = np.hypot((_cx + 0.5) * CELL - 320.0, (_cy + 0.5) * CELL - 240.0) > 300.0

    def infer(raw):
        up = np.rot90(raw, k=-1)  # 640 x 480 upright
        sq = np.zeros((640, 640), np.uint8)
        sq[:, 80:560] = up
        x = np.asarray(Image.fromarray(sq).resize((784, 784), Image.BILINEAR), np.float32) / 255.0
        x = ((np.repeat(x[None], 3, 0) - MEAN) / STD)[None].astype(np.float32)
        tok = sess.run(None, {"image": x})[0].astype(np.float32).reshape(3136, 1024)
        lg = tok @ A.T + c
        lg -= lg.max(1, keepdims=True)
        p = np.exp(lg)
        p /= p.sum(1, keepdims=True)
        pc = (p @ G.T).reshape(56, 56, 7)  # coarse probabilities on the token grid
        # bilinear to 640 x 640 per class, crop, back to the raw orientation, cell means
        big = np.stack([np.asarray(Image.fromarray(pc[:, :, j]).resize((640, 640), Image.BILINEAR)) for j in range(7)], -1)
        rawp = np.rot90(big[:, 80:560, :], k=1)  # 480 x 640 x 7, raw orientation
        cells = rawp.reshape(CH, CELL, CW, CELL, 7).mean((1, 3))
        lab = cells.argmax(-1).astype(np.uint8)
        lab[cells.max(-1) < PMIN] = 0  # not confident: other
        lab[OUTSIDE] = 0  # beyond the image circle (dark rim): other
        return lab

    t0 = time.time()
    infer(np.zeros((RAW_H, RAW_W), np.uint8))
    sys.stderr.write("sem_server: providers %s; warm-up %.2f s; ready\n" % (",".join(sess.get_providers()), time.time() - t0))
    sys.stderr.flush()
    out.write(b"SEMMASK1 %d %d %d 2\n" % (CELL, CW, CH))
    out.flush()
    n, tsum = 0, 0.0
    while True:
        h = read_exact(inp, REQ.size)
        if h == b"":
            break
        if h is None:
            fail("a request header cut short", 2)
        t_ns, cam, w, hh = REQ.unpack(h)
        if (w, hh) != (RAW_W, RAW_H):
            fail("request %d: image %d x %d (only %d x %d)" % (n, w, hh, RAW_W, RAW_H), 2)
        px = read_exact(inp, w * hh)
        if not px:
            fail("request %d: image cut short" % n, 2)
        t1 = time.time()
        lab = infer(np.frombuffer(px, np.uint8).reshape(hh, w))
        tsum += time.time() - t1
        out.write(struct.pack("<QB", t_ns, cam))
        out.write(lab.tobytes())
        out.flush()
        n += 1
    sys.stderr.write("sem_server: %d maps, %.3f s each; end of input\n" % (n, tsum / max(n, 1)))
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except BrokenPipeError:
        # (the estimator went away)
        try:
            sys.stderr.write("sem_server: output closed\n")
        except Exception:
            pass
        os._exit(0)
