/**
 * WebGL2 view of a 3D lattice: the faces of the visible cells that touch the medium, a
 * hidden type or the lattice edge, drawn as one instanced quad each and lit by a fixed
 * light. Faces darken along edges where the neighbouring voxel in the same surface
 * belongs to another cell, so cells stay distinct. Drag to orbit, wheel to zoom,
 * double-click to reset. Presentation only: it draws exactly the ids it receives.
 */

import { type ColorMode, type Rgb, cellColor, typeColor } from './palette';

export interface VolumeFrame {
  /** Cell ids, index `(z · height + y) · width + x` (0 = medium). */
  lattice: Uint32Array;
  cellTypes: Uint8Array;
  width: number;
  height: number;
  depth: number;
}

/** Bytes per face instance: x, y, z (u16), face, edge mask (u8), r, g, b (u8), padding. */
const STRIDE = 12;

/**
 * The six faces of a unit voxel: outward normal, first corner and in-plane axes `u`, `v`
 * (corners c0, c0 + u, c0 + u + v, c0 + v), in lattice coordinates.
 */
const FACES: readonly { n: readonly number[]; c0: readonly number[]; u: readonly number[]; v: readonly number[] }[] = [
  { n: [1, 0, 0], c0: [1, 0, 0], u: [0, 1, 0], v: [0, 0, 1] },
  { n: [-1, 0, 0], c0: [0, 0, 0], u: [0, 1, 0], v: [0, 0, 1] },
  { n: [0, 1, 0], c0: [0, 1, 0], u: [1, 0, 0], v: [0, 0, 1] },
  { n: [0, -1, 0], c0: [0, 0, 0], u: [1, 0, 0], v: [0, 0, 1] },
  { n: [0, 0, 1], c0: [0, 0, 1], u: [1, 0, 0], v: [0, 1, 0] },
  { n: [0, 0, -1], c0: [0, 0, 0], u: [1, 0, 0], v: [0, 1, 0] },
];

/** The faces of a frame as instance data (see `STRIDE`). */
export function buildFaces(
  frame: VolumeFrame,
  mode: ColorMode,
  hidden: ReadonlySet<number>,
): { data: Uint8Array; count: number } {
  const { lattice, cellTypes, width: w, height: h, depth: d } = frame;
  const plane = w * h;
  const visible = (id: number): boolean => id !== 0 && !hidden.has(cellTypes[id] ?? 0);
  const idAt = (x: number, y: number, z: number): number =>
    x < 0 || y < 0 || z < 0 || x >= w || y >= h || z >= d ? -1 : lattice[z * plane + y * w + x]!;
  const colors = new Map<number, Rgb>();
  const colorOf = (id: number): Rgb => {
    let c = colors.get(id);
    if (!c) {
      const t = cellTypes[id] ?? 0;
      c = mode === 'cell' ? cellColor(id, t) : typeColor(mode === 'grayscale' ? 'grayscale' : 'type', t);
      colors.set(id, c);
    }
    return c;
  };
  let capacity = 4096;
  let data = new Uint8Array(capacity * STRIDE);
  let view = new DataView(data.buffer);
  let count = 0;
  for (let z = 0; z < d; z++) {
    for (let y = 0; y < h; y++) {
      for (let x = 0; x < w; x++) {
        const id = lattice[z * plane + y * w + x]!;
        if (!visible(id)) {
          continue;
        }
        for (let f = 0; f < 6; f++) {
          const { n, u, v } = FACES[f]!;
          const across = idAt(x + n[0]!, y + n[1]!, z + n[2]!);
          if (across >= 0 && visible(across)) {
            continue;
          }
          // Edge bits: v = 0 (−v), u = 1 (+u), v = 1 (+v), u = 0 (−u).
          let mask = 0;
          const differs = (s: number, a: readonly number[]): boolean => idAt(x + s * a[0]!, y + s * a[1]!, z + s * a[2]!) !== id;
          if (differs(-1, v)) {
            mask |= 1;
          }
          if (differs(1, u)) {
            mask |= 2;
          }
          if (differs(1, v)) {
            mask |= 4;
          }
          if (differs(-1, u)) {
            mask |= 8;
          }
          if (count === capacity) {
            capacity *= 2;
            const grown = new Uint8Array(capacity * STRIDE);
            grown.set(data);
            data = grown;
            view = new DataView(data.buffer);
          }
          const o = count * STRIDE;
          view.setUint16(o, x, true);
          view.setUint16(o + 2, y, true);
          view.setUint16(o + 4, z, true);
          const c = colorOf(id);
          data[o + 6] = f;
          data[o + 7] = mask;
          data[o + 8] = c[0];
          data[o + 9] = c[1];
          data[o + 10] = c[2];
          count++;
        }
      }
    }
  }
  return { data: data.subarray(0, count * STRIDE), count };
}

const VERTEX = `#version 300 es
layout(location = 0) in uvec3 aPos;
layout(location = 1) in uvec2 aFaceMask;
layout(location = 2) in vec3 aColor;
uniform mat4 uViewProjection;
uniform vec3 uCenter;
uniform vec3 uC0[6];
uniform vec3 uU[6];
uniform vec3 uV[6];
uniform vec3 uN[6];
out vec3 vColor;
out vec2 vUv;
flat out uint vMask;
out float vLight;
const vec2 CORNERS[6] = vec2[6](vec2(0, 0), vec2(1, 0), vec2(1, 1), vec2(0, 0), vec2(1, 1), vec2(0, 1));
void main() {
  int f = int(aFaceMask.x);
  vec2 uv = CORNERS[gl_VertexID];
  vec3 p = vec3(aPos) + uC0[f] + uv.x * uU[f] + uv.y * uV[f];
  // Lattice rows grow downwards (as in the slice images): flip y.
  vec3 world = vec3(p.x - uCenter.x, uCenter.y - p.y, p.z - uCenter.z);
  gl_Position = uViewProjection * vec4(world, 1.0);
  vec3 n = uN[f];
  n.y = -n.y;
  vLight = 0.45 + 0.55 * max(dot(n, normalize(vec3(0.45, 0.7, 0.55))), 0.0) + 0.1 * max(dot(n, vec3(-0.5, -0.3, 0.2)), 0.0);
  vColor = aColor;
  vUv = uv;
  vMask = aFaceMask.y;
}`;

const FRAGMENT = `#version 300 es
precision mediump float;
in vec3 vColor;
in vec2 vUv;
flat in uint vMask;
in float vLight;
out vec4 outColor;
void main() {
  const float e = 0.09;
  bool edge = ((vMask & 1u) != 0u && vUv.y < e) || ((vMask & 2u) != 0u && vUv.x > 1.0 - e) ||
              ((vMask & 4u) != 0u && vUv.y > 1.0 - e) || ((vMask & 8u) != 0u && vUv.x < e);
  vec3 c = vColor * vLight * (edge ? 0.45 : 1.0);
  outColor = vec4(c, 1.0);
}`;

type Mat4 = Float32Array;

function perspective(fovY: number, aspect: number, near: number, far: number): Mat4 {
  const f = 1 / Math.tan(fovY / 2);
  const m = new Float32Array(16);
  m[0] = f / aspect;
  m[5] = f;
  m[10] = (far + near) / (near - far);
  m[11] = -1;
  m[14] = (2 * far * near) / (near - far);
  return m;
}

/** Column-major product a · b. */
function multiply(a: Mat4, b: Mat4): Mat4 {
  const m = new Float32Array(16);
  for (let c = 0; c < 4; c++) {
    for (let r = 0; r < 4; r++) {
      let s = 0;
      for (let k = 0; k < 4; k++) {
        s += a[k * 4 + r]! * b[c * 4 + k]!;
      }
      m[c * 4 + r] = s;
    }
  }
  return m;
}

/** Camera at `distance` from the origin, looking at it, after rotating the scene. */
function orbit(yaw: number, pitch: number, distance: number): Mat4 {
  const cy = Math.cos(yaw);
  const sy = Math.sin(yaw);
  const cp = Math.cos(pitch);
  const sp = Math.sin(pitch);
  // Rotation about y (yaw), then about x (pitch), then a translation along −z.
  const m = new Float32Array(16);
  m[0] = cy;
  m[1] = sp * sy;
  m[2] = -cp * sy;
  m[4] = 0;
  m[5] = cp;
  m[6] = sp;
  m[8] = sy;
  m[9] = -sp * cy;
  m[10] = cp * cy;
  m[14] = -distance;
  m[15] = 1;
  return m;
}

function compile(gl: WebGL2RenderingContext, type: number, source: string): WebGLShader {
  const shader = gl.createShader(type)!;
  gl.shaderSource(shader, source);
  gl.compileShader(shader);
  if (!gl.getShaderParameter(shader, gl.COMPILE_STATUS)) {
    throw new Error(gl.getShaderInfoLog(shader) ?? 'shader error');
  }
  return shader;
}

/** Interactive WebGL2 view of a 3D lattice. */
export class VolumeRenderer {
  private readonly gl: WebGL2RenderingContext | null;
  private program: WebGLProgram | null = null;
  private vao: WebGLVertexArrayObject | null = null;
  private buffer: WebGLBuffer | null = null;
  private frame: VolumeFrame | null = null;
  private mode: ColorMode = 'type';
  private hidden: ReadonlySet<number> = new Set();
  private faces = 0;
  private dirty = true;
  private yaw = -0.6;
  private pitch = 0.45;
  private zoom = 1;
  private drag: { x: number; y: number; yaw: number; pitch: number } | null = null;
  private readonly resizeObserver: ResizeObserver;
  private readonly controller = new AbortController();
  private raf = 0;

  constructor(private readonly canvas: HTMLCanvasElement) {
    this.gl = canvas.getContext('webgl2', { antialias: true });
    if (this.gl) {
      this.setup(this.gl);
    }
    const options = { signal: this.controller.signal };
    canvas.addEventListener('wheel', (e) => {
      e.preventDefault();
      this.zoom = Math.min(8, Math.max(0.3, this.zoom * (e.deltaY < 0 ? 1.15 : 1 / 1.15)));
      this.schedule();
    }, { passive: false, signal: this.controller.signal });
    canvas.addEventListener('pointerdown', (e) => {
      canvas.setPointerCapture(e.pointerId);
      this.drag = { x: e.clientX, y: e.clientY, yaw: this.yaw, pitch: this.pitch };
    }, options);
    canvas.addEventListener('pointermove', (e) => {
      if (!this.drag) {
        return;
      }
      this.yaw = this.drag.yaw + (e.clientX - this.drag.x) * 0.01;
      this.pitch = Math.max(-1.5, Math.min(1.5, this.drag.pitch + (e.clientY - this.drag.y) * 0.01));
      this.schedule();
    }, options);
    const endDrag = (): void => {
      this.drag = null;
    };
    canvas.addEventListener('pointerup', endDrag, options);
    canvas.addEventListener('pointercancel', endDrag, options);
    canvas.addEventListener('dblclick', () => {
      this.resetView();
    }, options);
    this.resizeObserver = new ResizeObserver(() => {
      this.schedule();
    });
    this.resizeObserver.observe(canvas);
  }

  /** Whether the browser offers WebGL2 (the view stays blank without it). */
  supported(): boolean {
    return this.gl !== null;
  }

  /** Number of faces drawn. */
  faceCount(): number {
    return this.faces;
  }

  dispose(): void {
    cancelAnimationFrame(this.raf);
    this.controller.abort();
    this.resizeObserver.disconnect();
    const gl = this.gl;
    if (gl) {
      gl.deleteBuffer(this.buffer);
      gl.deleteVertexArray(this.vao);
      gl.deleteProgram(this.program);
    }
  }

  setFrame(frame: VolumeFrame): void {
    this.frame = frame;
    this.dirty = true;
    this.schedule();
  }

  setMode(mode: ColorMode): void {
    this.mode = mode;
    this.dirty = true;
    this.schedule();
  }

  setHiddenTypes(types: readonly number[]): void {
    this.hidden = new Set(types);
    this.dirty = true;
    this.schedule();
  }

  zoomAt(factor: number): void {
    this.zoom = Math.min(8, Math.max(0.3, this.zoom * factor));
    this.schedule();
  }

  resetView(): void {
    this.yaw = -0.6;
    this.pitch = 0.45;
    this.zoom = 1;
    this.schedule();
  }

  private setup(gl: WebGL2RenderingContext): void {
    const program = gl.createProgram();
    gl.attachShader(program, compile(gl, gl.VERTEX_SHADER, VERTEX));
    gl.attachShader(program, compile(gl, gl.FRAGMENT_SHADER, FRAGMENT));
    gl.linkProgram(program);
    if (!gl.getProgramParameter(program, gl.LINK_STATUS)) {
      throw new Error(gl.getProgramInfoLog(program) ?? 'link error');
    }
    this.program = program;
    gl.useProgram(program);
    const flat = (key: 'c0' | 'u' | 'v' | 'n'): Float32Array => new Float32Array(FACES.flatMap((f) => [...f[key]]));
    gl.uniform3fv(gl.getUniformLocation(program, 'uC0'), flat('c0'));
    gl.uniform3fv(gl.getUniformLocation(program, 'uU'), flat('u'));
    gl.uniform3fv(gl.getUniformLocation(program, 'uV'), flat('v'));
    gl.uniform3fv(gl.getUniformLocation(program, 'uN'), flat('n'));
    this.vao = gl.createVertexArray();
    this.buffer = gl.createBuffer();
    gl.bindVertexArray(this.vao);
    gl.bindBuffer(gl.ARRAY_BUFFER, this.buffer);
    gl.enableVertexAttribArray(0);
    gl.vertexAttribIPointer(0, 3, gl.UNSIGNED_SHORT, STRIDE, 0);
    gl.vertexAttribDivisor(0, 1);
    gl.enableVertexAttribArray(1);
    gl.vertexAttribIPointer(1, 2, gl.UNSIGNED_BYTE, STRIDE, 6);
    gl.vertexAttribDivisor(1, 1);
    gl.enableVertexAttribArray(2);
    gl.vertexAttribPointer(2, 3, gl.UNSIGNED_BYTE, true, STRIDE, 8);
    gl.vertexAttribDivisor(2, 1);
    gl.bindVertexArray(null);
  }

  private schedule(): void {
    if (this.raf) {
      return;
    }
    this.raf = requestAnimationFrame(() => {
      this.raf = 0;
      this.draw();
    });
  }

  private draw(): void {
    const frame = this.frame;
    if (frame && this.dirty) {
      const { data, count } = buildFaces(frame, this.mode, this.hidden);
      this.faces = count;
      this.canvas.dataset.faces = String(count);
      if (this.gl) {
        this.gl.bindBuffer(this.gl.ARRAY_BUFFER, this.buffer);
        this.gl.bufferData(this.gl.ARRAY_BUFFER, data, this.gl.DYNAMIC_DRAW);
      }
      this.dirty = false;
    }
    const gl = this.gl;
    if (!gl || !this.program) {
      return;
    }
    const dpr = window.devicePixelRatio || 1;
    const w = Math.round(this.canvas.clientWidth * dpr);
    const h = Math.round(this.canvas.clientHeight * dpr);
    if (this.canvas.width !== w || this.canvas.height !== h) {
      this.canvas.width = w;
      this.canvas.height = h;
    }
    gl.viewport(0, 0, w, h);
    gl.clearColor(24 / 255, 24 / 255, 27 / 255, 1);
    gl.clear(gl.COLOR_BUFFER_BIT | gl.DEPTH_BUFFER_BIT);
    if (!frame || this.faces === 0 || w === 0 || h === 0) {
      return;
    }
    gl.enable(gl.DEPTH_TEST);
    gl.useProgram(this.program);
    const radius = 0.5 * Math.hypot(frame.width, frame.height, frame.depth);
    const fov = Math.PI / 4;
    const distance = radius / Math.sin(fov / 2) / this.zoom;
    const projection = perspective(fov, w / h, Math.max(0.1, distance - radius * 1.1), distance + radius * 1.1);
    gl.uniformMatrix4fv(gl.getUniformLocation(this.program, 'uViewProjection'), false, multiply(projection, orbit(this.yaw, this.pitch, distance)));
    gl.uniform3f(gl.getUniformLocation(this.program, 'uCenter'), frame.width / 2, frame.height / 2, frame.depth / 2);
    gl.bindVertexArray(this.vao);
    gl.drawArraysInstanced(gl.TRIANGLES, 0, 6, this.faces);
    gl.bindVertexArray(null);
  }
}
