// gl.js: the small amount of WebGL 2 and matrix code the page needs (no outside library).
// Matrices are Float32Array(16), column major, as WebGL takes them. The world has z up.
'use strict';

const M4 = {
  mul(a, b) {
    const o = new Float32Array(16);
    for (let c = 0; c < 4; c++)
      for (let r = 0; r < 4; r++)
        o[c * 4 + r] = a[r] * b[c * 4] + a[4 + r] * b[c * 4 + 1] + a[8 + r] * b[c * 4 + 2] + a[12 + r] * b[c * 4 + 3];
    return o;
  },
  perspective(fovy, aspect, near, far) {
    const f = 1 / Math.tan(fovy / 2), o = new Float32Array(16);
    o[0] = f / aspect; o[5] = f; o[10] = (far + near) / (near - far); o[11] = -1; o[14] = 2 * far * near / (near - far);
    return o;
  },
  // the view matrix of an eye at `e` looking at `t`, `up` the world's up direction
  lookAt(e, t, up) {
    let fx = t[0] - e[0], fy = t[1] - e[1], fz = t[2] - e[2];
    let n = Math.hypot(fx, fy, fz) || 1; fx /= n; fy /= n; fz /= n;
    let sx = fy * up[2] - fz * up[1], sy = fz * up[0] - fx * up[2], sz = fx * up[1] - fy * up[0];
    n = Math.hypot(sx, sy, sz) || 1; sx /= n; sy /= n; sz /= n;
    const ux = sy * fz - sz * fy, uy = sz * fx - sx * fz, uz = sx * fy - sy * fx;
    const o = new Float32Array(16);
    o[0] = sx; o[4] = sy; o[8] = sz; o[12] = -(sx * e[0] + sy * e[1] + sz * e[2]);
    o[1] = ux; o[5] = uy; o[9] = uz; o[13] = -(ux * e[0] + uy * e[1] + uz * e[2]);
    o[2] = -fx; o[6] = -fy; o[10] = -fz; o[14] = fx * e[0] + fy * e[1] + fz * e[2];
    o[15] = 1;
    return o;
  },
  // clip coordinates of a point: [x, y, z, w]
  project(m, p) {
    return [
      m[0] * p[0] + m[4] * p[1] + m[8] * p[2] + m[12],
      m[1] * p[0] + m[5] * p[1] + m[9] * p[2] + m[13],
      m[2] * p[0] + m[6] * p[1] + m[10] * p[2] + m[14],
      m[3] * p[0] + m[7] * p[1] + m[11] * p[2] + m[15]];
  },
};

// a vector turned by a quaternion (w x y z)
function qrot(q, v) {
  const w = q[0], x = q[1], y = q[2], z = q[3];
  const tx = 2 * (y * v[2] - z * v[1]), ty = 2 * (z * v[0] - x * v[2]), tz = 2 * (x * v[1] - y * v[0]);
  return [v[0] + w * tx + (y * tz - z * ty), v[1] + w * ty + (z * tx - x * tz), v[2] + w * tz + (x * ty - y * tx)];
}
// the product of two quaternions (w x y z)
function qmul(a, b) {
  return [
    a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3],
    a[0] * b[1] + a[1] * b[0] + a[2] * b[3] - a[3] * b[2],
    a[0] * b[2] - a[1] * b[3] + a[2] * b[0] + a[3] * b[1],
    a[0] * b[3] + a[1] * b[2] - a[2] * b[1] + a[3] * b[0]];
}

// One vertex format for everything: position (3 floats), colour (4 bytes), size (1 float; points only).
const VERT = 20;

class Mesh {
  // mode: gl.LINES, gl.LINE_STRIP or gl.POINTS
  constructor(gl, mode) {
    this.gl = gl; this.mode = mode; this.n = 0; this.cap = 0;
    this.vao = gl.createVertexArray(); this.buf = gl.createBuffer();
    gl.bindVertexArray(this.vao); gl.bindBuffer(gl.ARRAY_BUFFER, this.buf);
    gl.enableVertexAttribArray(0); gl.vertexAttribPointer(0, 3, gl.FLOAT, false, VERT, 0);
    gl.enableVertexAttribArray(1); gl.vertexAttribPointer(1, 4, gl.UNSIGNED_BYTE, true, VERT, 12);
    gl.enableVertexAttribArray(2); gl.vertexAttribPointer(2, 1, gl.FLOAT, false, VERT, 16);
    gl.bindVertexArray(null);
  }
  // replaces the content with the first n vertices of a VertexList
  set(list) {
    const gl = this.gl;
    gl.bindBuffer(gl.ARRAY_BUFFER, this.buf);
    const bytes = new Uint8Array(list.buf, 0, list.n * VERT);
    if (list.n > this.cap) { this.cap = Math.max(list.n, this.cap * 2); gl.bufferData(gl.ARRAY_BUFFER, this.cap * VERT, gl.DYNAMIC_DRAW); }
    gl.bufferSubData(gl.ARRAY_BUFFER, 0, bytes);
    this.n = list.n;
  }
  // appends the vertices from index `from` of a VertexList whose first `this.n` vertices are already here
  append(list) {
    const gl = this.gl;
    if (list.n <= this.n) return;
    if (list.n > this.cap) { this.n = 0; this.cap = 0; this.set(list); return; }
    gl.bindBuffer(gl.ARRAY_BUFFER, this.buf);
    gl.bufferSubData(gl.ARRAY_BUFFER, this.n * VERT, new Uint8Array(list.buf, this.n * VERT, (list.n - this.n) * VERT));
    this.n = list.n;
  }
  draw(first, count) {
    const gl = this.gl;
    if (first === undefined) { first = 0; count = this.n; }
    count = Math.min(count, this.n - first);
    if (count <= 0) return;
    gl.bindVertexArray(this.vao);
    gl.drawArrays(this.mode, first, count);
  }
}

// vertices being collected on the processor side
class VertexList {
  constructor(cap) { this.n = 0; this.grow(cap || 1024); }
  grow(cap) {
    const b = new ArrayBuffer(cap * VERT);
    if (this.buf) new Uint8Array(b).set(new Uint8Array(this.buf, 0, this.n * VERT));
    this.buf = b; this.f = new Float32Array(b); this.u = new Uint32Array(b); this.cap = cap;
  }
  clear() { this.n = 0; }
  // colour: 0xAABBGGRR (little endian bytes r g b a)
  push(x, y, z, rgba, size) {
    if (this.n >= this.cap) this.grow(this.cap * 2);
    const i = this.n * 5;
    this.f[i] = x; this.f[i + 1] = y; this.f[i + 2] = z; this.u[i + 3] = rgba; this.f[i + 4] = size || 1;
    this.n++;
  }
  line(a, b, rgba, rgba2) { this.push(a[0], a[1], a[2], rgba); this.push(b[0], b[1], b[2], rgba2 === undefined ? rgba : rgba2); }
}

// colour from css-like parts: r g b in 0..255, a in 0..1
function rgba(r, g, b, a) { return ((Math.round((a === undefined ? 1 : a) * 255) << 24) | (b << 16) | (g << 8) | r) >>> 0; }
function withAlpha(c, a) { return ((c & 0x00ffffff) | (Math.round(a * 255) << 24)) >>> 0; }

function makeProgram(gl) {
  const vs = `#version 300 es
    layout(location=0) in vec3 pos; layout(location=1) in vec4 col; layout(location=2) in float size;
    uniform mat4 mvp; uniform float psize; uniform float dim;
    out vec4 vcol;
    void main() { gl_Position = mvp * vec4(pos, 1.0); gl_PointSize = size * psize; vcol = vec4(col.rgb, col.a * dim); }`;
  const fs = `#version 300 es
    precision mediump float;
    in vec4 vcol; uniform float round; out vec4 o;
    void main() {
      if (round > 0.5) { vec2 d = gl_PointCoord - vec2(0.5); if (dot(d, d) > 0.25) discard; }
      o = vcol;
    }`;
  const sh = (type, src) => {
    const s = gl.createShader(type); gl.shaderSource(s, src); gl.compileShader(s);
    if (!gl.getShaderParameter(s, gl.COMPILE_STATUS)) throw new Error('shader: ' + gl.getShaderInfoLog(s));
    return s;
  };
  const p = gl.createProgram();
  gl.attachShader(p, sh(gl.VERTEX_SHADER, vs)); gl.attachShader(p, sh(gl.FRAGMENT_SHADER, fs));
  gl.linkProgram(p);
  if (!gl.getProgramParameter(p, gl.LINK_STATUS)) throw new Error('program: ' + gl.getProgramInfoLog(p));
  return { p, mvp: gl.getUniformLocation(p, 'mvp'), psize: gl.getUniformLocation(p, 'psize'), dim: gl.getUniformLocation(p, 'dim'), round: gl.getUniformLocation(p, 'round') };
}
