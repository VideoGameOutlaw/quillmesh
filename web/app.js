// Hand-written glue for the Quillmesh WebAssembly module (no bindings generator).
"use strict";

const state = { pts: [], segs: [], holes: [], mode: "delaunay", step: -1 };
let wasm = null;
let result = null;

const board = document.getElementById("board");
const ctx = board.getContext("2d");
const statsEl = document.getElementById("stats");
const errorEl = document.getElementById("error");
const angle = document.getElementById("angle");
const angleOut = document.getElementById("angleOut");
const area = document.getElementById("area");
const stepBtn = document.getElementById("step");
const stopBtn = document.getElementById("stopStep");

function view(type, which) {
  const ptr = wasm.qm_ptr(which);
  const len = wasm.qm_len(which);
  return new type(wasm.memory.buffer, ptr, len).slice();
}

function writeInput() {
  const data = [];
  for (const p of state.pts) data.push(p[0], p[1]);
  for (const s of state.segs) data.push(s[0], s[1]);
  for (const h of state.holes) data.push(h[0], h[1]);
  const ptr = wasm.qm_input(data.length);
  new Float64Array(wasm.memory.buffer, ptr, data.length).set(data);
}

function compute() {
  if (!wasm) return;
  writeInput();
  const modes = { delaunay: 0, constrained: 1, refined: 2, voronoi: 3 };
  let rc;
  if (state.step >= 0) {
    rc = wasm.qm_step(state.pts.length, state.step);
  } else {
    rc = wasm.qm_run(modes[state.mode], state.pts.length, state.segs.length, state.holes.length,
      parseFloat(angle.value), parseFloat(area.value));
  }
  if (rc !== 0) {
    const bytes = view(Uint8Array, 8);
    errorEl.textContent = new TextDecoder().decode(bytes);
    result = null;
  } else {
    errorEl.textContent = "";
    result = {
      pts: view(Float64Array, 0),
      tris: view(Uint32Array, 1),
      segs: view(Uint32Array, 2),
      cells: view(Float64Array, 3),
      cellLen: view(Uint32Array, 4),
      cavity: view(Uint32Array, 5),
      stats: view(Float64Array, 6),
    };
  }
  showStats();
  draw();
}

function showStats() {
  const rows = [];
  const name = state.step >= 0 ? "Bowyer-Watson step" : board.dataset.modeName || state.mode;
  rows.push(["View", name]);
  rows.push(["Input points", state.pts.length]);
  rows.push(["Segments", state.segs.length]);
  if (result) {
    const s = result.stats;
    rows.push(["Triangles", s[0]]);
    if (state.step >= 0) {
      rows.push(["Inserting", `point ${state.step + 1} of ${state.pts.length}`]);
      rows.push(["Cavity", `${result.cavity.length} triangles`]);
    } else if (state.mode === "refined") {
      rows.push(["Vertices", s[1]]);
      rows.push(["Steiner points", `${s[2]} (${s[6]} on segments)`]);
      if (s[0] > 0) {
        rows.push(["Min angle", `${s[3].toFixed(2)}°`]);
        rows.push(["Max angle", `${s[4].toFixed(2)}°`]);
      }
      if (s[5] > 0) rows.push(["Exempt", `${s[5]} at small input angles`]);
      if (s[7] > 0) rows.push(["Note", "stopped at 60 000 Steiner points"]);
    }
    if (s[0] === 0 && state.pts.length >= 3 && state.step < 0) rows.push(["Note", "all points collinear"]);
  }
  statsEl.replaceChildren(...rows.flatMap(([k, v]) => {
    const dt = document.createElement("dt");
    dt.textContent = k;
    const dd = document.createElement("dd");
    dd.textContent = String(v);
    return [dt, dd];
  }));
}

function size() {
  const r = board.getBoundingClientRect();
  return Math.max(1, Math.round(r.width));
}

function resize() {
  const dpr = window.devicePixelRatio || 1;
  const s = size();
  board.width = Math.round(s * dpr);
  board.height = Math.round(s * dpr);
  ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
  draw();
}

let drag = null;

function draw() {
  const s = size();
  ctx.clearRect(0, 0, s, s);
  ctx.lineJoin = "round";
  const X = (x) => x * s;
  const r = result;
  if (r) {
    const P = (i) => [X(r.pts[2 * i]), X(r.pts[2 * i + 1])];
    const cav = new Set(r.cavity);
    for (let t = 0; t < r.tris.length / 3; t++) {
      const [a, b, c] = [P(r.tris[3 * t]), P(r.tris[3 * t + 1]), P(r.tris[3 * t + 2])];
      ctx.beginPath();
      ctx.moveTo(a[0], a[1]);
      ctx.lineTo(b[0], b[1]);
      ctx.lineTo(c[0], c[1]);
      ctx.closePath();
      ctx.fillStyle = cav.has(t) ? "rgba(234, 120, 40, 0.45)" : (state.mode === "voronoi" && state.step < 0 ? "rgba(219,231,243,0.35)" : "#dbe7f3");
      ctx.fill();
      ctx.strokeStyle = state.mode === "voronoi" && state.step < 0 ? "rgba(30,58,95,0.35)" : "#1e3a5f";
      ctx.lineWidth = 0.8;
      ctx.stroke();
      if (cav.has(t)) {
        // Circumcircle of a cavity triangle: it contains the new point.
        const ax = b[0] - a[0], ay = b[1] - a[1], bx = c[0] - a[0], by = c[1] - a[1];
        const d = 2 * (ax * by - ay * bx);
        const la = ax * ax + ay * ay, lb = bx * bx + by * by;
        const ux = (by * la - ay * lb) / d, uy = (ax * lb - bx * la) / d;
        ctx.beginPath();
        ctx.arc(a[0] + ux, a[1] + uy, Math.hypot(ux, uy), 0, 2 * Math.PI);
        ctx.setLineDash([4, 4]);
        ctx.strokeStyle = "rgba(194, 65, 12, 0.7)";
        ctx.stroke();
        ctx.setLineDash([]);
      }
    }
    let off = 0;
    for (const n of r.cellLen) {
      if (n > 0) {
        ctx.beginPath();
        for (let k = 0; k < n; k++) {
          const x = X(r.cells[2 * (off + k)]), y = X(r.cells[2 * (off + k) + 1]);
          if (k === 0) ctx.moveTo(x, y); else ctx.lineTo(x, y);
        }
        ctx.closePath();
        ctx.strokeStyle = "#c2410c";
        ctx.lineWidth = 1.4;
        ctx.stroke();
      }
      off += n;
    }
    ctx.strokeStyle = "#111";
    ctx.lineWidth = 2.4;
    for (let k = 0; k < r.segs.length; k += 2) {
      const a = P(r.segs[k]), b = P(r.segs[k + 1]);
      ctx.beginPath();
      ctx.moveTo(a[0], a[1]);
      ctx.lineTo(b[0], b[1]);
      ctx.stroke();
    }
  }
  // Input segments, faint: the mesh draws the ones it honours in black.
  ctx.strokeStyle = "rgba(17,17,17,0.35)";
  ctx.lineWidth = 1.6;
  for (const [a, b] of state.segs) {
    ctx.beginPath();
    ctx.moveTo(X(state.pts[a][0]), X(state.pts[a][1]));
    ctx.lineTo(X(state.pts[b][0]), X(state.pts[b][1]));
    ctx.stroke();
  }
  state.pts.forEach((p, i) => {
    ctx.beginPath();
    const current = state.step >= 0 && i === state.step;
    ctx.arc(X(p[0]), X(p[1]), current ? 5 : 2.6, 0, 2 * Math.PI);
    ctx.fillStyle = current ? "#c2410c" : (state.step >= 0 && i > state.step ? "#9aa3ad" : "#1d2733");
    ctx.fill();
  });
  for (const h of state.holes) {
    ctx.font = "12px Verdana, sans-serif";
    ctx.fillStyle = "#5b6573";
    ctx.fillText("×", X(h[0]) - 4, X(h[1]) + 4);
  }
  if (drag && drag.moved) {
    ctx.strokeStyle = "#c2410c";
    ctx.lineWidth = 2;
    ctx.beginPath();
    ctx.moveTo(X(drag.start[0]), X(drag.start[1]));
    ctx.lineTo(X(drag.end[0]), X(drag.end[1]));
    ctx.stroke();
  }
}

function toWorld(e) {
  const r = board.getBoundingClientRect();
  const x = Math.min(1, Math.max(0, (e.clientX - r.left) / r.width));
  const y = Math.min(1, Math.max(0, (e.clientY - r.top) / r.height));
  return [x, y];
}

function nearest(p) {
  const tol = 14 / size();
  let best = -1, bd = tol * tol;
  state.pts.forEach((q, i) => {
    const d = (q[0] - p[0]) ** 2 + (q[1] - p[1]) ** 2;
    if (d <= bd) { bd = d; best = i; }
  });
  return best;
}

function pointIndex(p) {
  const i = nearest(p);
  if (i >= 0) return i;
  state.pts.push(p);
  return state.pts.length - 1;
}

board.addEventListener("pointerdown", (e) => {
  board.setPointerCapture(e.pointerId);
  const p = toWorld(e);
  drag = { start: p, end: p, moved: false };
});
board.addEventListener("pointermove", (e) => {
  if (!drag) return;
  drag.end = toWorld(e);
  const px = Math.hypot(drag.end[0] - drag.start[0], drag.end[1] - drag.start[1]) * size();
  if (px > 6) drag.moved = true;
  if (drag.moved) draw();
});
board.addEventListener("pointerup", (e) => {
  if (!drag) return;
  drag.end = toWorld(e);
  const d = drag;
  drag = null;
  if (d.moved) {
    const a = pointIndex(d.start);
    const b = pointIndex(d.end);
    if (a !== b) state.segs.push([a, b]);
  } else if (nearest(d.start) < 0) {
    state.pts.push(d.start);
  }
  if (state.step >= 0) state.step = Math.min(state.step, state.pts.length - 1);
  compute();
});

document.querySelectorAll("[data-mode]").forEach((b) => {
  b.addEventListener("click", () => {
    state.mode = b.dataset.mode;
    board.dataset.modeName = b.textContent;
    document.querySelectorAll("[data-mode]").forEach((o) => o.setAttribute("aria-pressed", String(o === b)));
    stopStepping();
  });
});

angle.addEventListener("input", () => {
  angleOut.textContent = parseFloat(angle.value).toFixed(1);
  if (state.mode === "refined") compute();
});
area.addEventListener("change", () => state.mode === "refined" && compute());

function stopStepping() {
  state.step = -1;
  stopBtn.disabled = true;
  stepBtn.textContent = "Step insertion";
  compute();
}

stepBtn.addEventListener("click", () => {
  if (state.pts.length === 0) return;
  state.step = state.step < 0 ? 0 : (state.step + 1) % state.pts.length;
  stopBtn.disabled = false;
  stepBtn.textContent = "Next point";
  compute();
});
stopBtn.addEventListener("click", stopStepping);

function lake() {
  state.pts = [];
  state.segs = [];
  state.holes = [];
  const loop = (cx, cy, rx, ry, n, wob) => {
    const base = state.pts.length;
    for (let k = 0; k < n; k++) {
      const t = (2 * Math.PI * k) / n;
      const w = 1 + wob * Math.sin(3 * t) + 0.5 * wob * Math.cos(5 * t);
      state.pts.push([cx + rx * w * Math.cos(t), cy + ry * w * Math.sin(t)]);
      state.segs.push([base + k, base + ((k + 1) % n)]);
    }
  };
  loop(0.5, 0.5, 0.44, 0.4, 36, 0.08);
  loop(0.36, 0.42, 0.1, 0.07, 10, 0.1);
  loop(0.66, 0.62, 0.07, 0.09, 9, 0.05);
  state.holes.push([0.36, 0.42], [0.66, 0.62]);
  state.mode = "refined";
  board.dataset.modeName = "Refined";
  document.querySelectorAll("[data-mode]").forEach((o) => o.setAttribute("aria-pressed", String(o.dataset.mode === "refined")));
  stopStepping();
}

function randomPoints() {
  // Small deterministic generator so the demo looks the same each time.
  let seed = (state.pts.length * 2654435761 + 12345) >>> 0;
  const rnd = () => {
    seed = (seed * 1664525 + 1013904223) >>> 0;
    return seed / 4294967296;
  };
  for (let k = 0; k < 40; k++) {
    const x = 0.05 + 0.9 * rnd();
    const y = 0.05 + 0.9 * rnd();
    state.pts.push([x, y]);
  }
  compute();
}

document.getElementById("lake").addEventListener("click", lake);
document.getElementById("random").addEventListener("click", randomPoints);
document.getElementById("clear").addEventListener("click", () => {
  state.pts = [];
  state.segs = [];
  state.holes = [];
  stopStepping();
});

window.addEventListener("resize", resize);

WebAssembly.instantiateStreaming
  ? WebAssembly.instantiateStreaming(fetch("dist/quillmesh.wasm"), {}).then(start, fallback)
  : fallback();

function fallback() {
  fetch("dist/quillmesh.wasm")
    .then((r) => r.arrayBuffer())
    .then((b) => WebAssembly.instantiate(b, {}))
    .then(start)
    .catch((e) => { errorEl.textContent = "Could not load the WebAssembly module: " + e; });
}

function start(res) {
  wasm = res.instance.exports;
  resize();
  lake();
}
