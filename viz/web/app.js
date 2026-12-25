// app.js: the page of the viewer. It asks the viewer program for frames, images, the trajectory and the map
// (the answers are described in src/serve.rs) and draws the image panels (2-D canvas) and the 3-D view (WebGL 2).
'use strict';

// ---------------------------------------------------------------- small helpers
const $ = (id) => document.getElementById(id);
const report = (m) => { try { fetch('/log?m=' + encodeURIComponent(String(m).slice(0, 600))); } catch (e) { /* nothing */ } };
window.addEventListener('error', (e) => report(`${e.message} @${(e.filename || '').split('/').pop()}:${e.lineno}`));
window.addEventListener('unhandledrejection', (e) => report('promise: ' + (e.reason && e.reason.stack || e.reason)));

const KIND = { CORNER: 0, PHOTO: 1, TIE: 2, MATCH: 3 };
const ST = { USED: 0, GATED: 1, WITH_POINT: 2, BEHIND: 3, UNUSED: 4 };
const OF = { NEW: 1, AGAIN: 2, PROBATION: 4, KEYRIG: 8, STRUCK: 16, NO_DEPTH: 32, DEAD: 64 };
const PF = { ACTIVE: 1, TRI: 2, ADMITTED: 4, KEYRIG: 8, DORMANT: 16, KEPT: 32, NEW: 64, SEEN: 128 };
const KIND_NAME = ['corner track', 'photometric patch', 'feature tie', 'matcher point'];
const STATE_NAME = ['used', 'gated', 'removed with its point', 'behind the camera', 'not used'];
// colours of the kinds, as css and as r g b
const KCSS = ['#ffb020', '#3ddc84', '#ff4fd8', '#4fc3f7'];
const KRGB = [[255, 176, 32], [61, 220, 132], [255, 79, 216], [79, 195, 247]];
const SEGRGB = [[79, 163, 255], [255, 140, 66], [120, 220, 120], [230, 110, 230], [240, 220, 90], [110, 220, 220]];
const RHO_FAR = 0.01;

// the sections of a binary answer: tag -> { entry, count, off }
function sections(buf) {
  const dv = new DataView(buf), s = {};
  let o = 0;
  while (o + 8 <= buf.byteLength) {
    const tag = dv.getUint8(o), entry = dv.getUint16(o + 2, true), count = dv.getUint32(o + 4, true);
    if (o + 8 + entry * count > buf.byteLength) break;
    s[tag] = { entry, count, off: o + 8 };
    o += 8 + entry * count;
  }
  return { dv, s };
}
async function getBin(url) {
  const r = await fetch(url);
  if (!r.ok) return null;
  return sections(await r.arrayBuffer());
}
const f3 = (dv, o) => [dv.getFloat32(o, true), dv.getFloat32(o + 4, true), dv.getFloat32(o + 8, true)];
const f4 = (dv, o) => [dv.getFloat32(o, true), dv.getFloat32(o + 4, true), dv.getFloat32(o + 8, true), dv.getFloat32(o + 12, true)];

// ---------------------------------------------------------------- state
const S = {
  status: null, meta: {}, cur: -1, want: -1, busy: false, playing: false, live: false, rate: 1, acc: 0,
  frame: null, imgs: [], imgId: -1,
  traj: { id0: 0, n: 0, p: new Float32Array(0), q: new Float32Array(0), fl: new Uint32Array(0), t: new Float32Array(0) },
  mapN: 0, mapFrame: new Uint32Array(1024), ties: [], tiesOf: new Map(), refs: [], rev: -1,
  rig: { frame: -1, want: -1, imgs: [null, null], px: null, n: 0 },
  sel: null, hist: [], histId: -1, refVer: [], key: '', cache: new Map(), dt: 0.1,
  cam: { target: [0, 0, 0], yaw: 0.6, pitch: 0.6, dist: 12, head: 0, headOk: false },
  dirty: true,
};
const params = new URLSearchParams(location.search);
// (for looking at the page's state from the browser's console)
window.viewer = { S };

// ---------------------------------------------------------------- frames
function parseFrame(b) {
  const { dv, s } = b;
  const h = s[1];
  if (!h) return null;
  let o = h.off;
  const f = {
    id: dv.getUint32(o, true), seg: dv.getUint32(o + 4, true), t: dv.getFloat64(o + 8, true), nobs: dv.getUint32(o + 16, true),
    npts: dv.getUint32(o + 20, true), ngate: dv.getUint32(o + 24, true), flags: dv.getUint32(o + 28, true), pos: f3(dv, o + 32),
    timing: f3(dv, o + 44), v: f3(dv, o + 56), ba: f3(dv, o + 68), bg: f3(dv, o + 80), trel: dv.getFloat32(o + 92, true), gtd: h.entry >= 100 ? dv.getFloat32(o + 96, true) : NaN,
    frames: [], cams: [], rigs: [], obs: null, pts: null,
  };
  if (s[3]) for (let i = 0; i < s[3].count; i++) { o = s[3].off + i * s[3].entry; f.frames.push({ id: dv.getInt32(o, true), flags: dv.getUint32(o + 4, true), p: f3(dv, o + 8), q: f4(dv, o + 20) }); }
  if (s[4]) for (let i = 0; i < s[4].count; i++) { o = s[4].off + i * s[4].entry; f.cams[dv.getUint32(o, true)] = { q: f4(dv, o + 4), t: f3(dv, o + 20) }; }
  if (s[5]) for (let i = 0; i < s[5].count; i++) { o = s[5].off + i * s[5].entry; f.rigs.push({ slot: dv.getInt32(o, true), frame: dv.getInt32(o + 4, true), flags: dv.getUint32(o + 8, true), npts: dv.getUint32(o + 12, true), p: f3(dv, o + 16), q: f4(dv, o + 28) }); }
  if (s[6]) {
    const n = s[6].count, e = s[6].entry;
    const ob = { n, id: new Int32Array(n), cam: new Uint8Array(n), kind: new Uint8Array(n), state: new Uint8Array(n), flags: new Uint8Array(n), px: new Float32Array(2 * n), r: new Float32Array(2 * n) };
    for (let i = 0; i < n; i++) {
      o = s[6].off + i * e;
      ob.id[i] = dv.getInt32(o, true); ob.cam[i] = dv.getUint8(o + 4); ob.kind[i] = dv.getUint8(o + 5); ob.state[i] = dv.getUint8(o + 6); ob.flags[i] = dv.getUint8(o + 7);
      ob.px[2 * i] = dv.getFloat32(o + 8, true); ob.px[2 * i + 1] = dv.getFloat32(o + 12, true);
      ob.r[2 * i] = dv.getFloat32(o + 16, true); ob.r[2 * i + 1] = dv.getFloat32(o + 20, true);
    }
    f.obs = ob;
  }
  if (s[7]) {
    const n = s[7].count, e = s[7].entry;
    const p = { n, id: new Int32Array(n), kind: new Uint8Array(n), flags: new Uint8Array(n), nobs: new Uint16Array(n), host: new Int32Array(n), born: new Int32Array(n), a: new Float32Array(3 * n), d: new Float32Array(3 * n), rho: new Float32Array(n), sr: new Float32Array(n), srm: new Float32Array(n), index: new Map() };
    for (let i = 0; i < n; i++) {
      o = s[7].off + i * e;
      p.id[i] = dv.getInt32(o, true); p.kind[i] = dv.getUint8(o + 4); p.flags[i] = dv.getUint8(o + 5); p.nobs[i] = dv.getUint16(o + 6, true);
      p.host[i] = dv.getInt32(o + 8, true); p.born[i] = dv.getInt32(o + 12, true);
      for (let k = 0; k < 3; k++) { p.a[3 * i + k] = dv.getFloat32(o + 16 + 4 * k, true); p.d[3 * i + k] = dv.getFloat32(o + 28 + 4 * k, true); }
      p.rho[i] = dv.getFloat32(o + 40, true); p.sr[i] = dv.getFloat32(o + 44, true); p.srm[i] = dv.getFloat32(o + 48, true);
      p.index.set(p.id[i], i);
    }
    f.pts = p;
  }
  return f;
}

async function loadImage(cam, id) {
  try {
    const r = await fetch(`/img/${cam}/${id}?k=${S.key}`);
    if (!r.ok) return null;
    return await createImageBitmap(await r.blob());
  } catch (e) { return null; }
}

async function loadFrame(id) {
  let f = S.cache.get(id);
  if (!f) {
    const b = await getBin(`/frame/${id}?k=${S.key}`);
    f = b ? parseFrame(b) : null;
    if (f) {
      S.cache.set(id, f);
      if (S.cache.size > 80) S.cache.delete(S.cache.keys().next().value);
    }
  }
  return f;
}

// Shows frame `id`; while one is being loaded only the newest request is kept.
async function show(id) {
  S.want = id;
  if (S.busy) return;
  S.busy = true;
  try {
    while (S.want !== S.cur || S.frame === null) {
      const want = S.want;
      const have = S.status && S.status.images !== 'none';
      const [f, ...ims] = await Promise.all([loadFrame(want), ...camOn.map((on, c) => (have && on ? loadImage(c, want) : null))]);
      if (!f) { S.cur = want; break; }
      for (const im of S.imgs) if (im && im.close) im.close();
      S.frame = f; S.imgs = ims; S.cur = want;
      for (let c = 0; c < ncam; c++) if (ims[c] && (isize[c][0] !== ims[c].width || isize[c][1] !== ims[c].height)) { isize[c] = [ims[c].width, ims[c].height]; layoutImages(); }
      if (f.pts) S.ptsOf = { id: f.id, pts: f.pts };
      history_push(f);
      S.dirty = true;
      pickRig();
      drawImages();
      updateInfo();
      if (S.want === want) break;
    }
  } finally { S.busy = false; }
}

// the pixel positions of the last frames, per camera, for the track tails: [{ id, map: point id -> [x, y] }]
function history_push(f) {
  const consecutive = f.id === S.histId + 1 || f.id === S.histId;
  if (!consecutive || S.hist.length !== ncam) S.hist = Array.from({ length: ncam }, () => []);
  if (f.id !== S.histId && f.obs) {
    const maps = Array.from({ length: ncam }, () => new Map());
    const ob = f.obs;
    for (let i = 0; i < ob.n; i++) if (ob.cam[i] < ncam && ob.state[i] !== ST.UNUSED) maps[ob.cam[i]].set(ob.id[i], [ob.px[2 * i], ob.px[2 * i + 1]]);
    for (let c = 0; c < ncam; c++) { S.hist[c].push(maps[c]); if (S.hist[c].length > 16) S.hist[c].shift(); }
  }
  S.histId = f.id;
}

// the tie that holds for point `id` at frame `frame`: the last one made up to then
function tieAt(id, frame) {
  const v = S.tiesOf.get(id);
  if (!v) return null;
  let best = null;
  for (const t of v) { if (t.frame <= frame) best = t; else break; }
  return best;
}

// ---------------------------------------------------------------- image panels
// The cameras of the record (its header: cams, cam<k>.name, cam<k>.rot, cam<k>.size, cam<k>.hide): how each image
// is turned to stand upright (degrees clockwise), its size in stored pixels (from the header, then from the first
// image), whether its pane is shown, and the transform of stored pixels to canvas pixels, for picking.
let ncam = 0;
const rot = [], isize = [], camOn = [], view2d = [];

// One pane and one "show" box per camera, from the record's header.
function setupCams(meta) {
  ncam = Math.max(1, Math.min(16, Number(meta.cams) || 2));
  const list = params.has('cams') ? params.get('cams').split(',').map(Number) : null;
  const box = $('camsel'), imgs = $('imgs'), before = $('r0').parentElement;
  for (let c = 0; c < ncam; c++) {
    rot[c] = Number(meta[`cam${c}.rot`]) || 0;
    isize[c] = meta[`cam${c}.size`] ? meta[`cam${c}.size`].split('x').map(Number) : [640, 480];
    camOn[c] = list ? list.includes(c) : (params.get('rgb') === '1' || meta[`cam${c}.hide`] !== '1');
    view2d[c] = null;
    const name = meta[`cam${c}.name`] || `camera ${c}`;
    const pane = document.createElement('div');
    pane.className = 'pane' + (camOn[c] ? '' : ' off');
    pane.innerHTML = `<canvas id="c${c}"></canvas><div class="tag" id="t${c}"></div>`;
    imgs.insertBefore(pane, before);
    $('t' + c).textContent = name;
    $('c' + c).addEventListener('click', (ev) => pick2d(c, ev));
    const lab = document.createElement('label');
    lab.innerHTML = `<input type="checkbox" id="cam${c}">`;
    lab.appendChild(document.createTextNode(name));
    box.appendChild(lab);
    $('cam' + c).checked = camOn[c];
    $('cam' + c).addEventListener('change', () => {
      camOn[c] = $('cam' + c).checked;
      pane.classList.toggle('off', !camOn[c]);
      layoutImages();
      const id = S.cur; S.cur = -2; show(id);
    });
  }
  S.imgs = new Array(ncam).fill(null);
  S.hist = Array.from({ length: ncam }, () => []);
  layoutImages();
}

// The grid of the image panes: the number of columns with which the images, standing upright, are drawn largest.
function layoutImages() {
  const el = $('imgs');
  const shapes = [];
  const up = (c) => (rot[c] === 90 || rot[c] === 270 ? [isize[c][1], isize[c][0]] : isize[c]);
  for (let c = 0; c < ncam; c++) if (camOn[c]) shapes.push(up(c));
  const rigOn = !$('r0').parentElement.classList.contains('off');
  if (rigOn) { shapes.push(up(0)); shapes.push(up(Math.min(1, ncam - 1))); }
  const n = Math.max(1, shapes.length), W = Math.max(1, el.clientWidth - 8), H = Math.max(1, el.clientHeight - 8);
  let best = 1, area = -1;
  for (let cols = 1; cols <= n; cols++) {
    const rows = Math.ceil(n / cols), cw = (W - 4 * (cols - 1)) / cols, ch = (H - 4 * (rows - 1)) / rows;
    let a = 0;
    for (const [w, h] of shapes) { const k = Math.min(cw / w, ch / h); a += k * k * w * h; }
    if (a > area * 1.001) { area = a; best = cols; }
  }
  el.style.gridTemplateColumns = `repeat(${best}, 1fr)`;
  el.style.gridTemplateRows = `repeat(${Math.ceil(n / best)}, 1fr)`;
}

function drawImages() {
  for (let c = 0; c < ncam; c++) drawImage(c);
  drawRig();
}

// The image `im` of camera `c` drawn upright into the canvas `cv`, as large as it fits. Returns the drawing context
// with stored-pixel coordinates, the transform (for picking) and the width of one screen pixel in image pixels.
function fitImage(cv, im, c) {
  const dpr = window.devicePixelRatio || 1;
  const cw = Math.max(1, Math.round(cv.clientWidth * dpr)), ch = Math.max(1, Math.round(cv.clientHeight * dpr));
  if (cv.width !== cw || cv.height !== ch) { cv.width = cw; cv.height = ch; }
  const g = cv.getContext('2d');
  g.setTransform(1, 0, 0, 1, 0, 0);
  g.fillStyle = '#0c0e11';
  g.fillRect(0, 0, cw, ch);
  const W = im ? im.width : isize[c][0], H = im ? im.height : isize[c][1];
  const r = rot[c], quarter = r === 90 || r === 270;
  const uw = quarter ? H : W, uh = quarter ? W : H; // size of the upright image
  const sc = Math.min(cw / uw, ch / uh);
  const ox = (cw - uw * sc) / 2, oy = (ch - uh * sc) / 2;
  // stored pixel (x, y) -> canvas: a rotation by r (clockwise) about the image, then the fit
  let m;
  if (r === 90) m = [0, sc, -sc, 0, ox + H * sc, oy];
  else if (r === 180) m = [-sc, 0, 0, -sc, ox + W * sc, oy + H * sc];
  else if (r === 270) m = [0, -sc, sc, 0, ox, oy + W * sc];
  else m = [sc, 0, 0, sc, ox, oy];
  g.setTransform(m[0], m[1], m[2], m[3], m[4], m[5]);
  if (im) g.drawImage(im, 0, 0);
  else { g.fillStyle = '#16191e'; g.fillRect(0, 0, W, H); }
  return { g, m, sc, lw: dpr / sc };
}

// the stored pixel under a mouse event, from the transform of `fitImage`
function pixelAt(cv, v, ev) {
  const dpr = window.devicePixelRatio || 1;
  const b = cv.getBoundingClientRect();
  const cx = (ev.clientX - b.left) * dpr, cy = (ev.clientY - b.top) * dpr;
  // invert the transform [a b c d e f]: canvas = (a x + c y + e, b x + d y + f)
  const [a, bb, cc, d, e, ff] = v.m, det = a * d - bb * cc;
  return [(d * (cx - e) - cc * (cy - ff)) / det - 0.5, (-bb * (cx - e) + a * (cy - ff)) / det - 0.5, (10 * dpr / v.sc) ** 2];
}

function drawImage(c) {
  const cv = $('c' + c);
  if (!camOn[c]) return;
  const { g, m, sc, lw } = fitImage(cv, S.imgs[c], c);
  view2d[c] = { m, sc };
  const f = S.frame;
  if (!f || !f.obs) return;
  const ob = f.obs;
  const showK = [$('k0').checked, $('k1').checked, $('k2').checked, $('k3').checked];
  const showS = [$('s0').checked, $('s1').checked, $('s1').checked, $('s4').checked, $('s4').checked];
  const tails = $('tails').checked, resid = $('resid').checked;
  const hist = S.hist[c];
  const R = (Math.max(isize[c][0], isize[c][1]) > 1000 ? 4.2 : 2.2) * lw; // (a large image is drawn small: larger marks)
  // tails first (under the dots)
  if (tails && hist.length > 1) {
    g.lineWidth = 1.1 * lw;
    for (let k = 0; k < 4; k++) {
      if (!showK[k]) continue;
      g.strokeStyle = KCSS[k];
      g.globalAlpha = 0.55;
      g.beginPath();
      for (let i = 0; i < ob.n; i++) {
        if (ob.cam[i] !== c || ob.kind[i] !== k || !showS[ob.state[i]] || ob.state[i] === ST.UNUSED) continue;
        const id = ob.id[i];
        let n = 0;
        for (let j = hist.length - 1; j >= 0; j--) {
          const p = hist[j].get(id);
          if (!p) break;
          if (n === 0) g.moveTo(p[0] + 0.5, p[1] + 0.5); else g.lineTo(p[0] + 0.5, p[1] + 0.5);
          n++;
        }
      }
      g.stroke();
    }
    g.globalAlpha = 1;
  }
  for (let i = 0; i < ob.n; i++) {
    if (ob.cam[i] !== c) continue;
    const k = Math.min(ob.kind[i], 3), st = ob.state[i], fl = ob.flags[i];
    if (!showK[k] || !showS[Math.min(st, 4)]) continue;
    const x = ob.px[2 * i] + 0.5, y = ob.px[2 * i + 1] + 0.5;
    g.fillStyle = KCSS[k]; g.strokeStyle = KCSS[k]; g.lineWidth = 1.2 * lw;
    if (st === ST.USED) {
      g.beginPath();
      if (fl & OF.KEYRIG) g.rect(x - R, y - R, 2 * R, 2 * R); else g.arc(x, y, R, 0, 6.2832);
      if (fl & (OF.PROBATION | OF.NO_DEPTH)) g.stroke(); else g.fill();
      if (fl & OF.NEW) { g.beginPath(); g.arc(x, y, 2.4 * R, 0, 6.2832); g.stroke(); }
      if (fl & OF.AGAIN) { g.beginPath(); g.arc(x, y, 2.0 * R, 0, 6.2832); g.stroke(); g.beginPath(); g.arc(x, y, 3.0 * R, 0, 6.2832); g.stroke(); }
    } else if (st === ST.GATED || st === ST.WITH_POINT) {
      const q = 2.2 * R;
      g.strokeStyle = st === ST.GATED ? '#ff4040' : KCSS[k];
      g.lineWidth = 1.6 * lw;
      g.beginPath(); g.moveTo(x - q, y - q); g.lineTo(x + q, y + q); g.moveTo(x - q, y + q); g.lineTo(x + q, y - q); g.stroke();
      if (st === ST.GATED) { g.strokeStyle = KCSS[k]; g.lineWidth = 1.0 * lw; g.beginPath(); g.arc(x, y, 1.6 * q, 0, 6.2832); g.stroke(); }
    } else {
      g.globalAlpha = 0.6; g.lineWidth = 0.9 * lw;
      g.beginPath();
      if (st === ST.BEHIND) g.rect(x - R, y - R, 2 * R, 2 * R); else g.arc(x, y, 1.3 * R, 0, 6.2832);
      g.stroke(); g.globalAlpha = 1;
    }
    if (resid && Number.isFinite(ob.r[2 * i])) {
      // the residual, enlarged 12 times (at most 60 pixels long): from the observed pixel towards the predicted one
      const rn = Math.hypot(ob.r[2 * i], ob.r[2 * i + 1]), z = Math.min(12, 60 / Math.max(rn, 1e-6));
      g.strokeStyle = '#ffffff'; g.lineWidth = 1.0 * lw;
      g.beginPath(); g.moveTo(x, y); g.lineTo(x + z * ob.r[2 * i], y + z * ob.r[2 * i + 1]); g.stroke();
    }
    if (S.sel !== null && ob.id[i] === S.sel) {
      g.strokeStyle = '#ffee55'; g.lineWidth = 2 * lw;
      g.beginPath(); g.arc(x, y, 5 * R, 0, 6.2832); g.stroke();
    }
  }
}

function pick2d(c, ev) {
  const v = view2d[c], f = S.frame;
  if (!v || !f || !f.obs) return;
  let [x, y, bd] = pixelAt($('c' + c), v, ev);
  let best = null;
  const ob = f.obs;
  for (let i = 0; i < ob.n; i++) {
    if (ob.cam[i] !== c) continue;
    const dd = (ob.px[2 * i] - x) ** 2 + (ob.px[2 * i + 1] - y) ** 2;
    if (dd < bd) { bd = dd; best = ob.id[i]; }
  }
  select(best);
}

function select(id) {
  S.sel = id;
  S.dirty = true;
  pickRig();
  drawImages();
  updateSel();
}

// ---------------------------------------------------------------- the place rig beside the current images
// The ties of the current frame: per place rig (by the frame it was) the tie points observed now.
function tiesNow() {
  const f = S.frame, by = new Map();
  if (!f || !f.obs) return by;
  const ob = f.obs, seen = new Set();
  for (let i = 0; i < ob.n; i++) {
    if (ob.kind[i] !== KIND.TIE || seen.has(ob.id[i])) continue;
    seen.add(ob.id[i]);
    const t = tieAt(ob.id[i], f.id);
    if (!t) continue;
    if (!by.has(t.rig)) by.set(t.rig, []);
    by.get(t.rig).push(t);
  }
  return by;
}

// Chooses the place rig to show: the one of the selected point when it is a tie, else the rig with most ties now.
function pickRig() {
  const by = tiesNow();
  let want = -1, n = 0;
  const st = S.sel !== null && S.frame ? tieAt(S.sel, S.frame.id) : null;
  if (st && by.has(st.rig)) { want = st.rig; n = by.get(st.rig).length; }
  else for (const [rig, v] of by) if (v.length > n) { n = v.length; want = rig; }
  const on = want >= 0 && $('strip').checked;
  if ($('r0').parentElement.classList.contains('off') === on) {
    for (const k of ['r0', 'r1']) $(k).parentElement.classList.toggle('off', !on);
    layoutImages();
  }
  S.rig.n = n;
  S.rig.ties = on ? by.get(want) : [];
  if (!on) { S.rig.want = -1; return; }
  if (want !== S.rig.want) {
    S.rig.want = want;
    loadRig(want);
  }
}

async function loadRig(frame) {
  const [i0, i1, b] = await Promise.all([loadImage(0, frame), ncam > 1 ? loadImage(1, frame) : null, getBin(`/rig/${frame}?k=${S.key}`)]);
  if (S.rig.want !== frame) return;
  let px = null;
  if (b && b.s[6]) {
    const { dv, s } = b, e = s[6];
    px = { n: e.count, id: new Int32Array(e.count), cam: new Uint8Array(e.count), xy: new Float32Array(2 * e.count) };
    for (let i = 0; i < e.count; i++) {
      const o = e.off + i * e.entry;
      px.id[i] = dv.getInt32(o, true); px.cam[i] = dv.getUint8(o + 4); px.xy[2 * i] = dv.getFloat32(o + 8, true); px.xy[2 * i + 1] = dv.getFloat32(o + 12, true);
    }
  }
  for (const im of S.rig.imgs) if (im && im.close) im.close();
  S.rig.frame = frame; S.rig.imgs = [i0, i1]; S.rig.px = px;
  drawRig();
}

const viewRig = [null, null];
function drawRig() {
  const R = S.rig, f = S.frame;
  if (R.want < 0 || !f) return;
  const ready = R.frame === R.want;
  const tp = trajPose(R.want), T = S.traj;
  const age = tp && f.id >= T.id0 && R.want >= T.id0 ? f.trel - T.t[R.want - T.id0] : NaN;
  for (let c = 0; c < Math.min(2, ncam); c++) {
    const { g, m, sc, lw } = fitImage($('r' + c), ready ? R.imgs[c] : null, c);
    viewRig[c] = { m, sc };
    if (!ready) continue;
    const r = 2.2 * lw;
    // every key pixel of the rig, faint; the ties of the current frame on top
    if (R.px) {
      g.strokeStyle = KCSS[KIND.TIE]; g.globalAlpha = 0.4; g.lineWidth = 0.8 * lw;
      g.beginPath();
      for (let i = 0; i < R.px.n; i++) if (R.px.cam[i] === c) { const x = R.px.xy[2 * i] + 0.5, y = R.px.xy[2 * i + 1] + 0.5; g.moveTo(x + r, y); g.arc(x, y, r, 0, 6.2832); }
      g.stroke(); g.globalAlpha = 1;
    }
    for (const t of R.ties) {
      const p = t.cam === c ? t.px : (t.cam2 === c ? t.px2 : null);
      if (!p || !Number.isFinite(p[0])) continue;
      g.fillStyle = KCSS[KIND.TIE];
      g.beginPath(); g.arc(p[0] + 0.5, p[1] + 0.5, 1.3 * r, 0, 6.2832); g.fill();
      if (t.id === S.sel) { g.strokeStyle = '#ffee55'; g.lineWidth = 2 * lw; g.beginPath(); g.arc(p[0] + 0.5, p[1] + 0.5, 5 * r, 0, 6.2832); g.stroke(); }
    }
  }
  $('rt0').textContent = `place rig: frame ${R.want}` + (Number.isFinite(age) ? `, ${age.toFixed(0)} s earlier` : '') + ` · ${R.n} ties now`;
}

function pickRigPixel(c, ev) {
  const v = viewRig[c];
  if (!v) return;
  let [x, y, bd] = pixelAt($('r' + c), v, ev);
  let best = null;
  for (const t of S.rig.ties) {
    const p = t.cam === c ? t.px : (t.cam2 === c ? t.px2 : null);
    if (!p) continue;
    const dd = (p[0] - x) ** 2 + (p[1] - y) ** 2;
    if (dd < bd) { bd = dd; best = t.id; }
  }
  select(best);
}

// ---------------------------------------------------------------- 3-D view
let gl = null, prog = null;
const meshes = {};
const lists = { traj: new VertexList(4096), map: new VertexList(65536), dynL: new VertexList(8192), dynP: new VertexList(4096), grid: new VertexList(512), here: new VertexList(2), refs: [] };
let trajEnd = new Int32Array(0); // per line of the trajectory mesh: the frame it ends at

function initGL() {
  const cv = $('gl');
  gl = cv.getContext('webgl2', { antialias: true, alpha: false });
  if (!gl) { $('msg').textContent = 'This browser has no WebGL 2: the 3-D view is off.'; return; }
  prog = makeProgram(gl);
  meshes.traj = new Mesh(gl, gl.LINES);
  meshes.map = new Mesh(gl, gl.POINTS);
  meshes.dynL = new Mesh(gl, gl.LINES);
  meshes.dynP = new Mesh(gl, gl.POINTS);
  meshes.grid = new Mesh(gl, gl.LINES);
  meshes.here = new Mesh(gl, gl.POINTS);
  meshes.refs = [];
  gl.enable(gl.BLEND);
  gl.blendFunc(gl.SRC_ALPHA, gl.ONE_MINUS_SRC_ALPHA);
}

function segColour(seg, a) { const c = SEGRGB[seg % SEGRGB.length]; return rgba(c[0], c[1], c[2], a); }

function buildTraj() {
  const T = S.traj, L = lists.traj;
  L.clear();
  const ends = [];
  let prev = -1;
  for (let i = 0; i < T.n; i++) {
    if (!(T.fl[i] & 1)) continue;
    if (prev >= 0 && (T.fl[prev] >>> 16) === (T.fl[i] >>> 16) && i - prev <= 50) {
      const c = segColour(T.fl[i] >>> 16, 1);
      L.push(T.p[3 * prev], T.p[3 * prev + 1], T.p[3 * prev + 2], c);
      L.push(T.p[3 * i], T.p[3 * i + 1], T.p[3 * i + 2], c);
      ends.push(i + T.id0);
    }
    prev = i;
  }
  trajEnd = Int32Array.from(ends);
  if (gl) meshes.traj.set(L);
  S.dirty = true;
}

// the number of entries of a sorted array that are <= v
function upto(arr, n, v) {
  let lo = 0, hi = n;
  while (lo < hi) { const m = (lo + hi) >> 1; if (arr[m] <= v) lo = m + 1; else hi = m; }
  return lo;
}

function trajPose(id) {
  const T = S.traj, i = id - T.id0;
  if (i < 0 || i >= T.n || !(T.fl[i] & 1)) return null;
  return { p: [T.p[3 * i], T.p[3 * i + 1], T.p[3 * i + 2]], q: [T.q[4 * i], T.q[4 * i + 1], T.q[4 * i + 2], T.q[4 * i + 3]] };
}

// a camera as lines: the pyramid of a view with its apex at `c`, axes from the quaternion `q` (z forward)
function frustum(L, c, q, size, col) {
  const k = 0.7 * size;
  const pts = [[-k, -k, size], [k, -k, size], [k, k, size], [-k, k, size]].map((v) => { const w = qrot(q, v); return [c[0] + w[0], c[1] + w[1], c[2] + w[2]]; });
  for (let i = 0; i < 4; i++) { L.line(c, pts[i], col); L.line(pts[i], pts[(i + 1) % 4], col); }
}
function axes(L, p, q, size, a) {
  const cols = [rgba(240, 80, 80, a), rgba(90, 220, 90, a), rgba(90, 140, 255, a)];
  for (let k = 0; k < 3; k++) { const v = [0, 0, 0]; v[k] = size; const w = qrot(q, v); L.line(p, [p[0] + w[0], p[1] + w[1], p[2] + w[2]], cols[k]); }
}
function body(L, f, p, q, size, col, a) {
  if (f.cams.length) {
    for (const c of f.cams) {
      if (!c) continue;
      const t = qrot(q, c.t);
      frustum(L, [p[0] + t[0], p[1] + t[1], p[2] + t[2]], qmul(q, c.q), size, col);
    }
  } else axes(L, p, q, size, a);
}

function uncColour(rel, a) {
  // green (well known) -> yellow -> red (poorly known)
  const x = Math.max(0, Math.min(1, rel / 0.5));
  const r = Math.round(255 * Math.min(1, 2 * x)), g = Math.round(255 * Math.min(1, 2 - 2 * x));
  return rgba(r, g, 60, a);
}

// The points to show with frame `f`: its own, or (a record with the points only in every nth frame) those of the
// last frame shown that had them, when that is not long before.
function cloud(f) {
  if (f.pts) return f.pts;
  const o = S.ptsOf;
  return o && f.id >= o.id && f.id - o.id <= 30 ? o.pts : null;
}

// the lines and points of the current frame
function buildDynamic() {
  const L = lists.dynL, P = lists.dynP, f = S.frame;
  L.clear(); P.clear();
  if (!f) return;
  const showK = [$('k0').checked, $('k1').checked, $('k2').checked, $('k3').checked];
  const mode = $('unc').value, k = Number($('ksig').value), byUnc = $('colour').value === 'unc', far = $('far').checked;
  // window frames
  for (const w of f.frames) {
    const newest = w.id === f.id;
    body(L, f, w.p, w.q, newest ? 0.35 : (w.flags & 1 ? 0.2 : 0.12), newest ? rgba(255, 255, 255, 1) : (w.flags & 1 ? rgba(255, 220, 120, 0.9) : rgba(190, 200, 215, 0.7)), newest ? 1 : 0.6);
  }
  if (!f.frames.length) { const tp = trajPose(f.id); if (tp) axes(L, tp.p, tp.q, 0.35, 1); }
  // keyrigs
  for (const r of f.rigs) {
    if (!(r.flags & 1)) continue;
    body(L, f, r.p, r.q, 0.3, r.flags & 2 ? rgba(255, 79, 216, 0.95) : rgba(120, 170, 230, 0.8), 0.8);
  }
  const pt = cloud(f);
  if (pt) {
    const cap = 60;
    for (let i = 0; i < pt.n; i++) {
      const kd = Math.min(pt.kind[i], 3);
      if (!showK[kd]) continue;
      const fl = pt.flags[i], rho = pt.rho[i];
      const ax = pt.a[3 * i], ay = pt.a[3 * i + 1], az = pt.a[3 * i + 2], dx = pt.d[3 * i], dy = pt.d[3 * i + 1], dz = pt.d[3 * i + 2];
      const dn = Math.hypot(dx, dy, dz) || 1;
      const sel = S.sel !== null && pt.id[i] === S.sel;
      if (!(fl & PF.TRI)) continue;
      const act = fl & PF.ACTIVE;
      if (!(rho >= RHO_FAR)) {
        if (far || sel) { // a direction: a tick on a shell around the current position
          const o = f.pos, s0 = 28 / dn, s1 = 30 / dn, c = rgba(KRGB[kd][0], KRGB[kd][1], KRGB[kd][2], sel ? 1 : 0.45);
          if (Number.isFinite(o[0])) L.line([o[0] + dx * s0, o[1] + dy * s0, o[2] + dz * s0], [o[0] + dx * s1, o[1] + dy * s1, o[2] + dz * s1], c);
        }
        continue;
      }
      const rel = pt.sr[i] / rho;
      const base = byUnc ? uncColour(rel, 1) : rgba(KRGB[kd][0], KRGB[kd][1], KRGB[kd][2], 1);
      const pa = sel ? 1 : (act ? 0.95 : 0.55);
      P.push(ax + dx / rho, ay + dy / rho, az + dz / rho, sel ? rgba(255, 238, 85, 1) : withAlpha(base, pa), sel ? 9 : (act ? 4 : 3));
      // the interval of the distance at k sigma of the inverse distance: from 1 / (rho + k sr) to 1 / (rho - k sr);
      // where rho - k sr is not positive the far end is open, and the line fades out
      const seg = (sr, alpha) => {
        if (!(sr > 0) || !Number.isFinite(sr)) return;
        const near = 1 / (rho + k * sr), lo = rho - k * sr;
        const a0 = [ax + dx * near, ay + dy * near, az + dz * near];
        const c0 = withAlpha(base, alpha);
        if (lo > 1 / (cap * dn)) L.line(a0, [ax + dx / lo, ay + dy / lo, az + dz / lo], c0);
        else { const e = Math.min(cap / dn, 4 / rho); L.line(a0, [ax + dx * e, ay + dy * e, az + dz * e], withAlpha(base, sel ? 1 : 0.5 * alpha), withAlpha(base, 0)); }
      };
      // (a point whose depth is poorly known has a long line: the longer, the fainter, so that the cloud stays readable)
      const kr = k * rel;
      const al = sel ? 1 : Math.max(0.05, 0.7 / (1 + 30 * kr * kr)) * (act ? 1 : 0.45);
      if (mode === 'cond' || mode === 'both') seg(pt.sr[i], al);
      if (mode === 'marg' || mode === 'both') seg(pt.srm[i], mode === 'both' ? 0.5 * al : al);
      // a tie: a line to the place rig that hosts it
      if (kd === KIND.TIE && (fl & PF.SEEN)) {
        const t = tieAt(pt.id[i], f.id);
        const rp = t ? trajPose(t.rig) : null;
        if (rp) L.line([ax + dx / rho, ay + dy / rho, az + dz / rho], rp.p, rgba(255, 79, 216, 0.35));
      }
    }
  }
  if (gl) { meshes.dynL.set(L); meshes.dynP.set(P); }
}

function buildGrid(cx, cy, z, step, n) {
  const L = lists.grid;
  L.clear();
  const x0 = Math.round(cx / step) * step, y0 = Math.round(cy / step) * step, e = n * step;
  for (let i = -n; i <= n; i++) {
    const a = i % 5 === 0 ? 0.28 : 0.12, c = rgba(150, 160, 175, a);
    L.line([x0 + i * step, y0 - e, z], [x0 + i * step, y0 + e, z], c);
    L.line([x0 - e, y0 + i * step, z], [x0 + e, y0 + i * step, z], c);
  }
  if (gl) meshes.grid.set(L);
}

function eye() {
  const c = S.cam, cp = Math.cos(c.pitch), sp = Math.sin(c.pitch);
  return [c.target[0] + c.dist * cp * Math.cos(c.yaw), c.target[1] + c.dist * cp * Math.sin(c.yaw), c.target[2] + c.dist * sp];
}

let mvp = new Float32Array(16);
function render() {
  if (!gl) return;
  const cv = $('gl'), dpr = window.devicePixelRatio || 1;
  const w = Math.max(1, Math.round(cv.clientWidth * dpr)), h = Math.max(1, Math.round(cv.clientHeight * dpr));
  if (cv.width !== w || cv.height !== h) { cv.width = w; cv.height = h; }
  gl.viewport(0, 0, w, h);
  gl.clearColor(0.078, 0.09, 0.11, 1);
  gl.clear(gl.COLOR_BUFFER_BIT);
  const c = S.cam;
  const up = Math.abs(c.pitch) > 1.55 ? [-Math.cos(c.yaw), -Math.sin(c.yaw), 0] : [0, 0, 1];
  const proj = M4.perspective(0.9, w / h, Math.max(0.02, c.dist * 0.02), Math.max(500, c.dist * 60));
  mvp = M4.mul(proj, M4.lookAt(eye(), c.target, up));
  gl.useProgram(prog.p);
  gl.uniformMatrix4fv(prog.mvp, false, mvp);
  gl.uniform1f(prog.psize, dpr);
  gl.uniform1f(prog.round, 0);
  gl.uniform1f(prog.dim, 1);
  // the ground grid, fine near and coarse far
  const step = c.dist < 25 ? 1 : (c.dist < 250 ? 10 : 100);
  // (about the ground under the wearer: the device is carried at head height)
  buildGrid(c.target[0], c.target[1], c.target[2] - 1.6, step, 30);
  meshes.grid.draw();
  if ($('map').checked) {
    gl.uniform1f(prog.round, 1);
    meshes.map.draw(0, upto(S.mapFrame, S.mapN, S.cur < 0 ? 0 : S.cur));
    gl.uniform1f(prog.round, 0);
  }
  // over the map (nothing here hides by depth): the references, and the trajectory, all of it faint and the part
  // up to the current frame bright
  // (lines are one pixel wide; from far these are drawn again one pixel to each side, so that they stay visible)
  const thick = (m, first, count) => {
    for (const [ox, oy] of (c.dist > 15 ? [[0, 0], [1, 0], [-1, 0], [0, 1], [0, -1]] : [[0, 0]])) {
      const t = mvp.slice();
      for (let k = 0; k < 4; k++) { t[4 * k] += ox * 2 / w * t[4 * k + 3]; t[4 * k + 1] += oy * 2 / h * t[4 * k + 3]; }
      gl.uniformMatrix4fv(prog.mvp, false, t);
      m.draw(first, count);
    }
    gl.uniformMatrix4fv(prog.mvp, false, mvp);
  };
  if ($('refs').checked) for (const m of meshes.refs) { gl.uniform1f(prog.dim, 0.7); thick(m); }
  gl.uniform1f(prog.dim, 0.25);
  meshes.traj.draw();
  gl.uniform1f(prog.dim, 1);
  thick(meshes.traj, 0, 2 * upto(trajEnd, trajEnd.length, S.cur));
  meshes.dynL.draw();
  gl.uniform1f(prog.round, 1);
  meshes.dynP.draw();
  // seen from far the rig is smaller than a pixel: a mark of fixed size where it is
  const here = S.frame ? (Number.isFinite(S.frame.pos[0]) ? S.frame.pos : (trajPose(S.frame.id) || {}).p) : null;
  if (here && c.dist > 40) {
    lists.here.clear();
    lists.here.push(here[0], here[1], here[2], rgba(10, 12, 16, 1), 13);
    lists.here.push(here[0], here[1], here[2], rgba(255, 255, 255, 1), 9);
    meshes.here.set(lists.here);
    meshes.here.draw();
  }
}

// the whole run seen from above: the view is put over the middle of the trajectory, far enough to hold all of it
function wholeRun() {
  const T = S.traj, c = S.cam;
  let lo = [Infinity, Infinity, Infinity], hi = [-Infinity, -Infinity, -Infinity], n = 0;
  for (let i = 0; i < T.n; i++) {
    if (!(T.fl[i] & 1)) continue;
    for (let k = 0; k < 3; k++) { const v = T.p[3 * i + k]; if (v < lo[k]) lo[k] = v; if (v > hi[k]) hi[k] = v; }
    n++;
  }
  if (!n) return false;
  // (the panel of the switches covers the right of the view and the frame's text its top: the run is fitted into
  // what is left of it)
  const cv = $('gl'), W = cv.clientWidth, H = Math.max(1, cv.clientHeight);
  const big = W > 700 && H > 500, cover = big ? $('panel').offsetWidth + 16 : 0, top = big ? $('info').offsetHeight + 16 : 0;
  const asp = Math.max(0.2, (W - cover) / (H - top));
  // (the view's half angle is 0.45 rad up and down; seen from above with this yaw, x runs to the right and y up)
  const t = Math.tan(0.45) * (H - top) / H, ex = (hi[0] - lo[0]) / 2 + 2, ey = (hi[1] - lo[1]) / 2 + 2;
  c.yaw = -Math.PI / 2; c.pitch = 1.5607;
  c.dist = Math.max(3, 1.12 * Math.max(ey / t, ex / (t * asp)));
  const mpp = 2 * c.dist * Math.tan(0.45) / H;   // metres per pixel
  // (the view is fitted at the height of the run's highest point: what lies lower is further from the eye and smaller)
  c.target = [(lo[0] + hi[0]) / 2 + cover / 2 * mpp, (lo[1] + hi[1]) / 2 + top / 2 * mpp, hi[2]];
  S.dirty = true;
  return true;
}

// the camera follows the current pose
function follow(dtReal) {
  const mode = $('follow').value, f = S.frame, c = S.cam;
  // "the whole run": placed once the trajectory is there, and again while the run grows; the view is then free
  if (mode === 'all') { if (S.traj.n !== S.allN && wholeRun()) S.allN = S.traj.n; return; }
  S.allN = -1;
  if (mode === 'free' || !f) return;
  let p = f.pos;
  if (!Number.isFinite(p[0])) { const tp = trajPose(f.id); if (!tp) return; p = tp.p; }
  const a = Math.min(1, dtReal * 6);
  for (let k = 0; k < 3; k++) c.target[k] += (p[k] - c.target[k]) * a;
  // the heading: the direction of travel when moving, held when slow
  const sp = Math.hypot(f.v[0], f.v[1]);
  if (sp > 0.25) {
    const hd = Math.atan2(f.v[1], f.v[0]);
    if (!c.headOk) { c.head = hd; c.headOk = true; }
    let d = hd - c.head;
    d = Math.atan2(Math.sin(d), Math.cos(d));
    c.head += d * Math.min(1, dtReal * 1.2);
  }
  if (mode === 'behind' && c.headOk) {
    let d = c.head + Math.PI - c.yaw;
    d = Math.atan2(Math.sin(d), Math.cos(d));
    c.yaw += d * Math.min(1, dtReal * 3);
    c.pitch += (0.42 - c.pitch) * Math.min(1, dtReal * 3);
  } else if (mode === 'top') {
    c.pitch += (1.5607 - c.pitch) * Math.min(1, dtReal * 4);
    let d = -Math.PI / 2 - c.yaw;
    d = Math.atan2(Math.sin(d), Math.cos(d));
    c.yaw += d * Math.min(1, dtReal * 4);
  }
}

function pick3d(ev) {
  const f = S.frame;
  const pt = f ? cloud(f) : null;
  if (!pt) return select(null);
  const cv = $('gl'), b = cv.getBoundingClientRect();
  const mx = (ev.clientX - b.left) / b.width * 2 - 1, my = 1 - (ev.clientY - b.top) / b.height * 2;
  let best = null, bd = (12 / b.width * 2) ** 2;
  for (let i = 0; i < pt.n; i++) {
    const rho = pt.rho[i];
    if (!(pt.flags[i] & PF.TRI) || !(rho >= RHO_FAR)) continue;
    const q = M4.project(mvp, [pt.a[3 * i] + pt.d[3 * i] / rho, pt.a[3 * i + 1] + pt.d[3 * i + 1] / rho, pt.a[3 * i + 2] + pt.d[3 * i + 2] / rho]);
    if (q[3] <= 0) continue;
    const dd = (q[0] / q[3] - mx) ** 2 + ((q[1] / q[3] - my) * b.height / b.width) ** 2;
    if (dd < bd) { bd = dd; best = pt.id[i]; }
  }
  select(best);
}

// ---------------------------------------------------------------- text
function updateInfo() {
  const f = S.frame, st = S.status;
  if (!f) return;
  const ob = f.obs;
  const nk = [0, 0, 0, 0], ns = [0, 0, 0, 0, 0];
  if (ob) for (let i = 0; i < ob.n; i++) { if (ob.state[i] === ST.USED) nk[Math.min(ob.kind[i], 3)]++; ns[Math.min(ob.state[i], 4)]++; }
  for (let k = 0; k < 4; k++) $('n' + k).textContent = nk[k];
  $('m0').textContent = ns[0]; $('m1').textContent = ns[1] + ns[2]; $('m4').textContent = ns[3] + ns[4];
  const fx = (x, n) => Number.isFinite(x) ? x.toFixed(n) : '-';
  const lines = [];
  lines.push(`frame ${f.id}   t ${f.t.toFixed(3)} s   segment ${f.seg}`);
  lines.push(`position ${fx(f.pos[0], 2)} ${fx(f.pos[1], 2)} ${fx(f.pos[2], 2)} m   speed ${fx(Math.hypot(f.v[0], f.v[1], f.v[2]), 2)} m/s`);
  let l = `observations ${ob ? ob.n : 0}  used ${ns[0]}  gated ${ns[1] + ns[2]}`;
  if (f.pts) l += `   points ${f.pts.n}`;
  lines.push(l);
  if (f.frames.length > 1 || f.rigs.length) lines.push(`window ${f.frames.length} frames   keyrigs ${f.rigs.filter((r) => r.flags & 1).length}`);
  if (Number.isFinite(f.timing[2])) lines.push(`frame time ${fx(f.timing[2], 1)} ms  (solve ${fx(f.timing[0], 1)}, slide ${fx(f.timing[1], 1)})`);
  if (Number.isFinite(f.gtd)) lines.push(`distance from the ground truth ${f.gtd < 1 ? (100 * f.gtd).toFixed(1) + ' cm' : f.gtd.toFixed(2) + ' m'}`);
  if (st && (st.gaps || st.dropped)) lines.push(`frames dropped by the recorder: ${Math.max(st.gaps, st.dropped)}`);
  if (!(f.flags & 1)) lines.push('the filter has not started yet (no estimate)');
  else if (!trajPose(f.id)) lines.push('this frame is not in the trajectory (removed at a restart)');
  if (st) for (const r of st.restarts) if (r.frame >= f.id && r.frame - f.id <= 50) lines.push(`restart at frame ${r.frame} (${r.rule})`);
  $('info').textContent = lines.join('\n');
  $('clock').textContent = `frame ${f.id} / ${st ? st.last : '?'}   ${fx(f.trel, 1)} s`;
  $('slider').value = f.id;
  updateSel();
}

function updateSel() {
  const el = $('sel'), f = S.frame, id = S.sel;
  if (id === null || !f) { el.style.display = 'none'; return; }
  const lines = [`point ${id}`];
  const ob = f.obs;
  let kind = -1;
  if (ob) for (let i = 0; i < ob.n; i++) if (ob.id[i] === id) {
    kind = ob.kind[i];
    let l = `  camera ${ob.cam[i]}: ${STATE_NAME[Math.min(ob.state[i], 4)]}  pixel ${ob.px[2 * i].toFixed(1)} ${ob.px[2 * i + 1].toFixed(1)}`;
    if (Number.isFinite(ob.r[2 * i])) l += `  residual ${Math.hypot(ob.r[2 * i], ob.r[2 * i + 1]).toFixed(2)} px`;
    const fl = ob.flags[i], w = [];
    if (fl & OF.NEW) w.push('new'); if (fl & OF.AGAIN) w.push('found again'); if (fl & OF.PROBATION) w.push('on probation'); if (fl & OF.KEYRIG) w.push('hosted by a keyrig'); if (fl & OF.STRUCK) w.push('struck'); if (fl & OF.DEAD) w.push('dropped for good'); if (fl & OF.NO_DEPTH) w.push('no depth yet');
    if (w.length) l += '  (' + w.join(', ') + ')';
    lines.push(l);
  }
  const pt = cloud(f), i = pt ? pt.index.get(id) : undefined;
  if (i !== undefined) {
    kind = pt.kind[i];
    const rho = pt.rho[i], dn = Math.hypot(pt.d[3 * i], pt.d[3 * i + 1], pt.d[3 * i + 2]);
    const fl = pt.flags[i], w = [];
    if (fl & PF.ACTIVE) w.push('active'); if (!(fl & PF.TRI)) w.push('no depth yet'); if (fl & PF.DORMANT) w.push('dormant'); if (fl & PF.KEYRIG) w.push('hosted by a keyrig'); if (fl & PF.KEPT) w.push('kept');
    lines.push(`  ${w.join(', ')}   host frame ${pt.host[i]}   age ${f.id - pt.born[i]} frames   observations ${pt.nobs[i]}`);
    if (fl & PF.TRI) {
      const k = Number($('ksig').value);
      const range = (sr) => {
        if (!(sr > 0)) return '-';
        const lo = dn / (rho + k * sr), hi = rho - k * sr > 0 ? (dn / (rho - k * sr)).toFixed(2) : 'open';
        return `${lo.toFixed(2)} .. ${hi} m`;
      };
      lines.push(`  distance ${rho > 0 ? (dn / rho).toFixed(2) : 'far'} m   inverse distance ${rho.toFixed(4)} 1/m`);
      lines.push(`  ${k} sigma, given the poses: ${range(pt.sr[i])}`);
      if (Number.isFinite(pt.srm[i])) lines.push(`  ${k} sigma, marginal:        ${range(pt.srm[i])}`);
    }
  }
  if (kind >= 0) lines[0] += `   ${KIND_NAME[Math.min(kind, 3)]}`;
  const t = tieAt(id, f.id);
  if (t) lines.push(`  tie: made at frame ${t.frame} in the place rig of frame ${t.rig}` + (t.cam2 !== 255 ? ' (both cameras)' : ''));
  if (lines.length === 1) lines.push('  not in this frame');
  el.textContent = lines.join('\n');
  el.style.display = 'block';
}

// ---------------------------------------------------------------- data that grows
async function refreshTraj() {
  const T = S.traj, st = S.status;
  if (!st || st.last < 0) return;
  const id0 = st.id0;
  const n = st.last - id0 + 1;
  // the poses of the window change until they leave it: the tail is asked for again
  let from = T.id0 === id0 && T.n > 0 ? Math.max(id0, T.id0 + T.n - 400) : id0;
  if (T.id0 !== id0) { T.n = 0; from = id0; }
  const b = await getBin('/traj?from=' + from);
  if (!b || !b.s[20]) return;
  const { dv, s } = b, e = s[20];
  const need = Math.max(n, from - id0 + e.count);
  if (T.p.length < 3 * need) {
    const cap = Math.max(need, 2 * T.n, 1024);
    const p = new Float32Array(3 * cap), q = new Float32Array(4 * cap), fl = new Uint32Array(cap), t = new Float32Array(cap);
    p.set(T.p.subarray(0, 3 * T.n)); q.set(T.q.subarray(0, 4 * T.n)); fl.set(T.fl.subarray(0, T.n)); t.set(T.t.subarray(0, T.n));
    T.p = p; T.q = q; T.fl = fl; T.t = t;
  }
  for (let i = 0; i < e.count; i++) {
    const o = e.off + i * e.entry, k = dv.getInt32(o, true) - id0;
    if (k < 0) continue;
    T.fl[k] = dv.getUint32(o + 4, true);
    for (let j = 0; j < 3; j++) T.p[3 * k + j] = dv.getFloat32(o + 8 + 4 * j, true);
    for (let j = 0; j < 4; j++) T.q[4 * k + j] = dv.getFloat32(o + 20 + 4 * j, true);
    T.t[k] = dv.getFloat32(o + 36, true);
  }
  T.id0 = id0; T.n = Math.max(T.n, from - id0 + e.count);
  buildTraj();
}

async function refreshMap() {
  const st = S.status;
  while (st && S.mapN < st.map) {
    const b = await getBin('/map?from=' + S.mapN);
    if (!b || !b.s[21] || b.s[21].count === 0) break;
    const { dv, s } = b, e = s[21], L = lists.map;
    if (S.mapFrame.length < S.mapN + e.count) { const g = new Uint32Array(Math.max(2 * S.mapFrame.length, S.mapN + e.count)); g.set(S.mapFrame.subarray(0, S.mapN)); S.mapFrame = g; }
    const byUnc = $('colour').value === 'unc';
    for (let i = 0; i < e.count; i++) {
      const o = e.off + i * e.entry, rel = dv.getFloat32(o + 12, true), kd = Math.min(dv.getUint8(o + 16), 3);
      const a = Math.max(0.2, Math.min(0.85, 0.95 - 1.5 * rel));
      L.push(dv.getFloat32(o, true), dv.getFloat32(o + 4, true), dv.getFloat32(o + 8, true), byUnc ? uncColour(rel, a) : rgba(KRGB[kd][0], KRGB[kd][1], KRGB[kd][2], a), 2);
      S.mapFrame[S.mapN + i] = dv.getUint32(o + 20, true);
    }
    S.mapN += e.count;
    if (gl) meshes.map.append(L);
    S.dirty = true;
  }
  $('nmap').textContent = S.mapN;
}

async function refreshTies() {
  const st = S.status;
  if (!st || S.ties.length >= st.ties) return;
  const b = await getBin('/ties?from=' + S.ties.length);
  if (!b || !b.s[23]) return;
  const { dv, s } = b, e = s[23];
  for (let i = 0; i < e.count; i++) {
    const o = e.off + i * e.entry;
    const t = { frame: dv.getUint32(o, true), id: dv.getInt32(o + 4, true), rig: dv.getInt32(o + 8, true), cam: dv.getUint8(o + 12), cam2: dv.getUint8(o + 13), px: [dv.getFloat32(o + 16, true), dv.getFloat32(o + 20, true)], px2: [dv.getFloat32(o + 24, true), dv.getFloat32(o + 28, true)] };
    S.ties.push(t);
    if (!S.tiesOf.has(t.id)) S.tiesOf.set(t.id, []);
    S.tiesOf.get(t.id).push(t);
  }
}

async function refreshRefs() {
  const st = S.status;
  if (!st || !gl) return;
  // (the estimate's first segment is blue: the first reference is drawn in a warm colour)
  const cols = [rgba(255, 190, 110, 1), rgba(200, 255, 160, 1), rgba(140, 200, 255, 1)];
  const css = ['#ffbe6e', '#c8ffa0', '#8cc8ff'];
  for (let k = 0; k < st.refs.length; k++) {
    // (a reference is read once; the ground truth again when the viewer has fitted it anew: its `ver`)
    const ver = st.refs[k].ver || 0;
    if (k < meshes.refs.length && S.refVer[k] === ver) continue;
    const b = await getBin('/ref/' + k);
    if (!b || !b.s[22]) break;
    // segments, so that a hole in the reference (a point that is not a number) breaks the line
    const { dv, s } = b, e = s[22], L = new VertexList(2 * e.count + 2);
    let prev = null;
    for (let i = 0; i < e.count; i++) {
      const o = e.off + i * e.entry, p = [dv.getFloat32(o, true), dv.getFloat32(o + 4, true), dv.getFloat32(o + 8, true)];
      if (!Number.isFinite(p[0])) { prev = null; continue; }
      if (prev) L.line(prev, p, cols[k % 3]);
      prev = p;
    }
    if (k < meshes.refs.length) meshes.refs[k].set(L);
    else {
      const m = new Mesh(gl, gl.LINES);
      m.set(L);
      meshes.refs.push(m);
      const d = document.createElement('div');
      d.className = 'row';
      d.id = 'ref' + k;
      $('reflist').appendChild(d);
    }
    S.refVer[k] = ver;
    $('ref' + k).innerHTML = `<span><span class="sw" style="background:${css[k % 3]}"></span> ${st.refs[k].name.replace(/[<&]/g, '')}</span>`;
  }
  S.dirty = true;
}

let polling = false;
async function poll() {
  if (polling) return;
  polling = true;
  try {
    const r = await fetch('/status');
    const st = await r.json();
    const first = S.status === null;
    if (S.rev !== st.rev && !first) {
      // segments or a restart changed what was already sent: everything again
      S.traj.n = 0; S.mapN = 0; lists.map.clear(); if (gl) meshes.map.n = 0;
      S.cache.clear();
    }
    S.rev = st.rev;
    S.status = st;
    const sl = $('slider');
    if (st.last >= 0) { sl.min = st.first; sl.max = st.last; }
    $('state').textContent = st.loading ? `reading the record: ${st.frames} frames` : (st.ended ? `${st.frames} frames` : `live: ${st.frames} frames`);
    $('live').style.display = st.ended ? 'none' : '';
    await refreshTraj();
    await refreshMap();
    await refreshTies();
    await refreshRefs();
    drawTimeline();
    if (st.last >= 0) {
      if (S.cur < 0) {
        const want = Number(params.get('frame'));
        if (!st.ended && !params.has('frame')) setLive(true);
        show(params.has('frame') ? Math.max(st.first, Math.min(st.last, want)) : (S.live ? st.last : st.first));
      } else if (S.live && S.want !== st.last) show(st.last);
    }
  } catch (e) { $('state').textContent = 'no answer from the viewer program'; }
  polling = false;
}

// The strip above the slider: the segments of the trajectory in their colours, the restarts (red), the frames in
// which tie points were made (magenta).
function drawTimeline() {
  const st = S.status, cv = $('tl');
  if (!st || st.last <= st.first) return;
  const dpr = window.devicePixelRatio || 1, w = Math.max(1, Math.round(cv.clientWidth * dpr)), h = Math.max(1, Math.round(cv.clientHeight * dpr));
  if (cv.width !== w || cv.height !== h) { cv.width = w; cv.height = h; }
  const g = cv.getContext('2d');
  g.clearRect(0, 0, w, h);
  // (the slider's thumb is 16 px wide: its centre runs from 8 px to the width minus 8 px)
  const pad = 8 * dpr, x = (f) => pad + (f - st.first) / (st.last - st.first) * (w - 2 * pad);
  g.fillStyle = '#2a303a';
  g.fillRect(pad, h * 0.35, w - 2 * pad, h * 0.3);
  for (const s of st.segs) {
    if (s.first < 0) continue;
    const c = SEGRGB[s.seg % SEGRGB.length];
    g.fillStyle = `rgb(${c[0]},${c[1]},${c[2]})`;
    const a = x(s.first), b = x(s.end === 0 || s.last < 0 ? st.last : s.last);
    g.fillRect(a, h * 0.35, Math.max(1, b - a), h * 0.3);
  }
  g.fillStyle = KCSS[KIND.TIE];
  let last = -1e9;
  for (const t of S.ties) { const a = Math.round(x(t.frame)); if (a !== last) { g.fillRect(a, 0, 1, h * 0.3); last = a; } }
  g.fillStyle = '#ff4040';
  for (const r of st.restarts) g.fillRect(x(r.frame) - dpr, 0, 2 * dpr, h);
}

// ---------------------------------------------------------------- controls
function setPlaying(p) { S.playing = p; $('play').innerHTML = p ? '&#10074;&#10074;' : '&#9654;'; if (p) setLive(false); }
function setLive(v) { S.live = v; $('live').classList.toggle('on', v); if (v) { S.playing = false; $('play').innerHTML = '&#9654;'; } }
function step(d) {
  const st = S.status;
  if (!st) return;
  setLive(false);
  show(Math.max(st.first, Math.min(st.last, (S.want < 0 ? st.first : S.want) + d)));
}

function setup() {
  $('play').onclick = () => setPlaying(!S.playing);
  $('back').onclick = () => { setPlaying(false); step(-1); };
  $('fwd').onclick = () => { setPlaying(false); step(1); };
  $('live').onclick = () => { setLive(!S.live); if (S.live && S.status) show(S.status.last); };
  $('rate').onchange = () => { S.rate = Number($('rate').value); };
  $('slider').oninput = () => { setLive(false); show(Number($('slider').value)); };
  for (const id of ['k0', 'k1', 'k2', 'k3', 's0', 's1', 's4', 'tails', 'resid', 'unc', 'ksig', 'far', 'map', 'refs', 'follow']) $(id).addEventListener('change', () => { S.dirty = true; drawImages(); updateSel(); });
  $('colour').addEventListener('change', () => { S.mapN = 0; lists.map.clear(); if (gl) meshes.map.n = 0; S.dirty = true; refreshMap(); });
  for (let c = 0; c < 2; c++) $('r' + c).addEventListener('click', (ev) => pickRigPixel(c, ev));
  $('strip').addEventListener('change', () => { pickRig(); drawImages(); });
  window.addEventListener('resize', () => { layoutImages(); drawImages(); drawTimeline(); S.dirty = true; });
  window.addEventListener('keydown', (ev) => {
    if (ev.target.tagName === 'SELECT' || ev.target.tagName === 'INPUT' && ev.target.type !== 'range' && ev.target.type !== 'checkbox') return;
    if (ev.key === ' ') { setPlaying(!S.playing); ev.preventDefault(); }
    else if (ev.key === 'ArrowRight') { setPlaying(false); step(ev.shiftKey ? 10 : 1); ev.preventDefault(); }
    else if (ev.key === 'ArrowLeft') { setPlaying(false); step(ev.shiftKey ? -10 : -1); ev.preventDefault(); }
    else if (ev.key === 'f' || ev.key === 'F') { const s = $('follow'); s.selectedIndex = (s.selectedIndex + 1) % s.options.length; S.dirty = true; }
    else if (ev.key === 'Escape') select(null);
  });
  // the 3-D view's mouse
  const cv = $('gl');
  let drag = null;
  cv.addEventListener('contextmenu', (ev) => ev.preventDefault());
  cv.addEventListener('pointerdown', (ev) => { drag = { x: ev.clientX, y: ev.clientY, pan: ev.button !== 0 || ev.shiftKey, moved: false }; cv.setPointerCapture(ev.pointerId); });
  cv.addEventListener('pointermove', (ev) => {
    if (!drag) return;
    const dx = ev.clientX - drag.x, dy = ev.clientY - drag.y, c = S.cam;
    if (Math.abs(dx) + Math.abs(dy) > 2) drag.moved = true;
    drag.x = ev.clientX; drag.y = ev.clientY;
    const fol = $('follow');
    if (drag.pan) {
      // along the view's right and its forward direction on the ground
      const k = c.dist * 0.0016, rx = -Math.sin(c.yaw), ry = Math.cos(c.yaw), fx = -Math.cos(c.yaw), fy = -Math.sin(c.yaw);
      c.target[0] += (-dx * rx + dy * fx) * k; c.target[1] += (-dx * ry + dy * fy) * k;
      if (fol.value !== 'free') fol.value = 'free';
    } else {
      c.yaw -= dx * 0.006; c.pitch = Math.max(-1.56, Math.min(1.5607, c.pitch + dy * 0.006));
      if (fol.value === 'behind' || fol.value === 'top') fol.value = 'track';
    }
    S.dirty = true;
  });
  cv.addEventListener('pointerup', (ev) => { if (drag && !drag.moved) pick3d(ev); drag = null; });
  cv.addEventListener('wheel', (ev) => { S.cam.dist = Math.max(0.3, Math.min(5000, S.cam.dist * Math.exp(ev.deltaY * 0.0012))); S.dirty = true; ev.preventDefault(); }, { passive: false });
  if (params.has('follow')) $('follow').value = params.get('follow');
  if (params.has('dist')) S.cam.dist = Number(params.get('dist'));
  if (params.has('unc')) $('unc').value = params.get('unc');
  if (params.get('unused') === '1') $('s4').checked = true;
}

let lastT = 0;
function tick(t) {
  const dtReal = Math.min(0.25, (t - lastT) / 1000 || 0);
  lastT = t;
  const st = S.status;
  if (S.playing && st && S.cur >= 0) {
    S.acc += dtReal * S.rate / S.dt;
    const n = Math.floor(S.acc);
    if (n > 0) {
      S.acc -= n;
      const next = Math.min(st.last, Math.max(S.want, S.cur) + n);
      if (next >= st.last && st.ended) setPlaying(false);
      // when frames arrive slower than they are asked for, the newest request wins: frames are skipped, not queued
      show(S.busy ? Math.min(next, S.cur + Math.max(1, Math.round(S.rate * 3))) : next);
    }
  }
  const before = S.cam.target.concat([S.cam.yaw, S.cam.pitch]);
  follow(dtReal);
  const after = S.cam.target.concat([S.cam.yaw, S.cam.pitch]);
  if (before.some((v, i) => Math.abs(v - after[i]) > 1e-5)) S.dirty = true;
  if (S.dirty) {
    S.dirty = false;
    buildDynamic();
    render();
  }
  requestAnimationFrame(tick);
}

async function main() {
  setup();
  try { initGL(); } catch (e) { report('gl: ' + e.message); $('msg').textContent = '3-D view: ' + e.message; gl = null; }
  try {
    S.meta = await (await fetch('/meta')).json();
    S.key = S.meta['viewer.key'] || '';
    $('name').textContent = S.meta.name || 'srif viewer';
    document.title = (S.meta.name || 'srif') + ' - viewer';
  } catch (e) { report('meta: ' + e); }
  setupCams(S.meta);
  await poll();
  setInterval(() => { if (S.status && S.status.ended && !S.status.loading) return; poll(); }, 400);
  requestAnimationFrame(tick);
}
main();
