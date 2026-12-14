/* Optics Lab. Double precision rays, linear radiance until presentation.
 * No frame buffer or previous camera enters the forward model. */
"use strict";
const Optics = (() => {
  const EPS = 1e-7,
    TINY = 1e-14,
    DEG = Math.PI / 180;
  const { min, max, abs, sqrt, cos, sin, floor } = Math;
  const unit = (a) => {
    const r = Math.hypot(...a);
    return a.map((x) => x / r);
  };
  const dot = (a, b) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
  const add = (a, b, t) => [a[0] + t * b[0], a[1] + t * b[1], a[2] + t * b[2]];
  const vector = () => new Float64Array(3);
  const sparse = new WeakMap();

  // A slab entry and exit, intersected with an optional ellipsoid.
  function hit(s, o, d) {
    let a = -Infinity,
      b = Infinity;
    for (let k = 0; k < 3; k++) {
      if (abs(d[k]) < TINY) {
        if (o[k] < s.low_mm[k] || o[k] > s.high_mm[k]) return Infinity;
      } else {
        const x = (s.low_mm[k] - o[k]) / d[k],
          y = (s.high_mm[k] - o[k]) / d[k];
        a = max(a, min(x, y));
        b = min(b, max(x, y));
      }
    }
    if (b <= EPS || a > b) return Infinity;
    if (s.radii_mm) {
      let A = 0,
        B = 0,
        C = -1;
      for (let k = 0; k < 3; k++) {
        const q = (o[k] - s.center_mm[k]) / s.radii_mm[k],
          u = d[k] / s.radii_mm[k];
        A += u * u;
        B += q * u;
        C += q * q;
      }
      const det = B * B - A * C;
      if (det < 0) return Infinity;
      const r = sqrt(det);
      a = max(a, (-B - r) / A);
      b = min(b, (-B + r) / A);
    }
    return a <= b && b > EPS ? (a > EPS ? a : b) : Infinity;
  }

  function paint(s, x, rgb) {
    const pat = s.pattern;
    let c = s.color,
      f = 1;
    if (pat) {
      if (pat.inset_rgb && abs(x[1] - s.low_mm[1]) <= EPS && x[2] > s.low_mm[2] + pat.inset_base_mm) {
        let q2 = 0;
        for (let k = 0; k < 3; k++) q2 += ((x[k] - s.center_mm[k]) / s.radii_mm[k]) ** 2;
        if (q2 < pat.inset_radius_fraction ** 2) c = pat.inset_rgb;
      }
      f += pat.contrast * sin(dot(x, pat.sine_rad_mm)) * cos(dot(x, pat.cosine_rad_mm));
    }
    for (let k = 0; k < 3; k++) rgb[k] = c[k] * f;
  }

  // This is the directional lamp + fill response in transport.trace.
  function shade(scene, obj, x, d, rgb, albedo, blockers) {
    const n = scene.normal,
      l = scene.lamp;
    let near = Infinity,
      side = -1;
    for (let i = 0; i < 6; i++) {
      const t = abs(x[i % 3] - (i < 3 ? obj.low_mm : obj.high_mm)[i % 3]);
      if (t < near) {
        side = i;
        near = t;
      }
    }
    if (obj.radii_mm && near > EPS) {
      for (let k = 0; k < 3; k++) n[k] = (x[k] - obj.center_mm[k]) / obj.radii_mm[k] ** 2;
      const r = sqrt(dot(n, n));
      for (let k = 0; k < 3; k++) n[k] /= r;
    } else {
      n[0] = n[1] = n[2] = 0;
      n[side % 3] = side < 3 ? -1 : 1;
    }
    let h = max(0, dot(n, l));
    if (h > 0) {
      for (let k = 0; k < 3; k++) x[k] += 10 * EPS * n[k];
      for (const other of blockers) {
        if (hit(other, x, l) < Infinity) {
          h = 0;
          break;
        }
      }
    }
    const spec =
      obj.gloss && h > 0 ? obj.gloss * 17 * min(1, max(0, dot(l, d) - 2 * h * dot(n, d))) ** 32 : 0;
    for (let k = 0; k < 3; k++) rgb[k] = (scene.fill + h) * (1 - obj.gloss) * albedo[k] + h * spec;
  }

  function unpack(src) {
    if (src.dense) return src.dense;
    if (!sparse.has(src)) {
      const v = new Float64Array(3 * src.cells ** 3);
      for (let j = 0; j < src.indices.length; j++) v.set(src.rgb_per_mm[j], 3 * src.indices[j]);
      sparse.set(src, v);
    }
    return sparse.get(src);
  }

  // Integrate the exact length inside each cell. At parallel boundaries
  // use the half-open interval [low, high). Never march past a real hit.
  function grid(scene, o, d, stop, rgb) {
    const { edge, delta, id, sign, low, side, step, n, vox } = scene;
    let t = 0,
      end = stop;
    for (let k = 0; k < 3; k++) {
      if (abs(d[k]) < TINY) {
        if (o[k] < low[k] || o[k] >= low[k] + side) return;
      } else {
        const x = (low[k] - o[k]) / d[k],
          y = (low[k] + side - o[k]) / d[k];
        t = max(t, min(x, y));
        end = min(end, max(x, y));
      }
    }
    if (t >= end) return;
    for (let k = 0; k < 3; k++) {
      id[k] = min(n - 1, max(0, floor((o[k] + t * d[k] - low[k]) / step)));
      sign[k] = d[k] > 0 ? 1 : -1;
      if (abs(d[k]) < TINY) {
        edge[k] = delta[k] = Infinity;
      } else {
        edge[k] = (low[k] + step * (id[k] + (sign[k] > 0 ? 1 : 0)) - o[k]) / d[k];
        delta[k] = step / abs(d[k]);
      }
    }
    while (t < end) {
      const next = min(end, edge[0], edge[1], edge[2]);
      if (next > t) {
        const j = 3 * ((id[0] * n + id[1]) * n + id[2]),
          len = next - t;
        rgb[0] += len * vox[j];
        rgb[1] += len * vox[j + 1];
        rgb[2] += len * vox[j + 2];
        if (scene.segments)
          scene.segments.push({ near: t, far: next, rgb: [vox[j], vox[j + 1], vox[j + 2]] });
      }
      if (next >= end) break;
      for (let k = 0; k < 3; k++)
        if (edge[k] <= next) {
          id[k] += sign[k];
          if (id[k] < 0 || id[k] >= n) return;
          edge[k] += delta[k];
        }
      t = max(t, next);
    }
  }

  function shells(scene, o, d, stop, rgb) {
    const z = o[2] - scene.originalHeight,
      src = scene.src;
    const axis = -o[0] * d[0] - o[1] * d[1] - z * d[2];
    const b2 =
      (o[1] * d[2] - z * d[1]) ** 2 + (z * d[0] - o[0] * d[2]) ** 2 + (o[0] * d[1] - o[1] * d[0]) ** 2;
    let prev = 0;
    for (let j = 0; j < src.radii_mm.length; j++) {
      const det = src.radii_mm[j] ** 2 - b2;
      if (det <= 0) continue;
      const h = sqrt(det);
      const chord = max(0, min(stop, axis + h) - max(0, axis - h));
      const val = src.rgb_per_mm[j],
        len = chord - prev;
      for (let k = 0; k < 3; k++) rgb[k] += len * val[k];
      prev = chord;
    }
    if (scene.segments) {
      const edges = [0];
      for (const radius of src.radii_mm) {
        const det = radius * radius - b2;
        if (det <= 0) continue;
        const h = sqrt(det);
        edges.push(max(0, min(stop, axis - h)), max(0, min(stop, axis + h)));
      }
      edges.sort((a, b) => a - b);
      for (let i = 1; i < edges.length; i++) {
        const near = edges[i - 1],
          far = edges[i];
        if (far <= near) continue;
        const r2 = b2 + ((near + far) / 2 - axis) ** 2;
        const j = src.radii_mm.findIndex((r) => r * r >= r2);
        if (j >= 0) scene.segments.push({ near, far, rgb: src.rgb_per_mm[j] });
      }
    }
  }

  function prepare(job, p, quadrature) {
    const a = DEG * p.azimuth_deg,
      e = DEG * p.elevation_deg,
      r = DEG * p.rotation_deg;
    const right = [cos(a), sin(a), 0],
      up = [-sin(a) * sin(e), cos(a) * sin(e), cos(e)];
    const out = [sin(a) * cos(e), -cos(a) * cos(e), sin(e)];
    const foot = job.center_height_mm - job.side_mm / 2;
    const center = [0, 0, foot + (job.side_mm * p.scale) / 2];
    const origin = add(add(center, out, p.distance_mm), right, p.eye_offset_mm);
    const focus = p.focus_dpt === null ? 1 / p.distance_mm : p.focus_dpt / 1000;
    const chief = { o: origin, shift: [0, 0, 0], weight: 1 };
    const pupils =
      p.pupil_mm === 0 || p.samples === 1
        ? [chief]
        : quadrature[p.samples].map(([u, v, w]) => {
            const off = right.map((x, k) => p.pupil_mm * (u * x + v * up[k]));
            return { o: add(origin, off, 1), shift: off.map((x) => -x * focus), weight: w };
          });
    const spec = job.specimens[p.specimen],
      src = spec.emitters[p.emitter];
    const props = job.objects.slice();
    if (p.support) props.push(job.support);
    if (p.blocker !== "off") {
      const stop = { ...job["blocker_" + p.blocker] };
      for (const key of ["low_mm", "high_mm", "center_mm"])
        if (stop[key]) stop[key] = add(stop[key], [1, 0, 0], p.slide_mm);
      props.push(stop);
    }
    const side = job.side_mm,
      n = src.cells || 1;
    const panel = p.model === "panel" || p.model === "lenslet" ? job.panel : null;
    const size = panel
      ? panel.active_pixels.map((x) => panel.pixel_pitch_mm * x)
      : job.window_mm.map((x) => x * p.window_fraction);
    const group = panel && p.model === "lenslet" ? panel.blocks[p.block_index] : 1;
    return {
      center,
      origin,
      right,
      up,
      out,
      focus,
      pupils,
      chief,
      spec,
      src,
      props,
      side,
      n,
      p,
      segments: null,
      baseSlope: center.map((x, k) => (x - origin[k]) / p.distance_mm),
      slopeScale: p.field_mm / p.distance_mm,
      w: size.map((x) => x / 2),
      panel,
      group,
      foot,
      originalHeight: job.center_height_mm,
      lensPitch: panel ? group * panel.pixel_pitch_mm : 0,
      panelDir: vector(),
      panelOrigin: vector(),
      panelHit: vector(),
      cc: cos(r),
      ss: sin(r),
      fill: job.fill,
      lamp: unit(job.toward_light),
      low: [-side / 2, -side / 2, foot],
      step: side / n,
      vox: src.kind === "grid" ? unpack(src) : null,
      normal: vector(),
      point: vector(),
      base: vector(),
      target: vector(),
      signal: vector(),
      edge: vector(),
      delta: vector(),
      id: vector(),
      sign: vector(),
      dir: vector(),
      local: vector(),
      localDir: vector(),
      row: new Float64Array(14),
    };
  }

  function bin(x) {
    const t = Math.round(x);
    return abs(x - t) <= 1e-10 ? t : floor(x);
  }

  function panelColor(scene, eye, d, stop, rgb) {
    if (eye[2] <= 0 || d[2] >= -TINY) return;
    const feed = -eye[2] / d[2];
    if (feed > stop + EPS) return;
    const {
      p,
      panel,
      group,
      lensPitch,
      cc,
      ss,
      originalHeight,
      side,
      foot,
      panelDir: ray,
      panelOrigin: o,
      panelHit: x,
    } = scene;
    const top = originalHeight + side;
    for (let k = 0; k < 2; k++) {
      const count = panel.active_pixels[k] / group;
      const tile = bin((eye[k] + feed * d[k]) / lensPitch + count / 2);
      if (tile < 0 || tile >= count) return;
      const center = (tile + 0.5 - count / 2) * lensPitch;
      let slope = 0;
      if (group > 1) {
        const pixel = bin(group / 2 - p.f_number * group * (d[k] / d[2]));
        if (pixel < 0 || pixel >= group) return;
        slope = ((group - 1) / 2 - pixel) / (p.f_number * group);
      }
      o[k] = (center + top * slope) / p.scale;
      ray[k] = -slope;
    }
    o[2] = foot + (top - foot) / p.scale;
    ray[2] = -1;
    const inv = 1 / sqrt(dot(ray, ray));
    const ox = o[0],
      dx = ray[0];
    o[0] = ox * cc + o[1] * ss;
    o[1] = o[1] * cc - ox * ss;
    ray[0] = (dx * cc + ray[1] * ss) * inv;
    ray[1] = (ray[1] * cc - dx * ss) * inv;
    ray[2] = -inv;
    let nearest = Infinity,
      surf = null;
    for (const obj of scene.spec.reference) {
      const t = hit(obj, o, ray);
      if (t < nearest) {
        nearest = t;
        surf = obj;
      }
    }
    if (!surf) return;
    for (let k = 0; k < 3; k++) x[k] = o[k] + nearest * ray[k];
    paint(surf, x, rgb);
    if (scene.spec.lighting === "directional") shade(scene, surf, x, ray, rgb, rgb, scene.spec.reference);
    for (let k = 0; k < 3; k++) rgb[k] = panel.transmission * min(1, rgb[k]);
  }

  // The result vector holds reference RGB, candidate RGB, isolated reference
  // and emitted contributions, visible fraction and direct fraction.
  function sample(scene, u, v, pupil, row, chief) {
    const {
      dir: d,
      p,
      right,
      up,
      slopeScale,
      baseSlope,
      local: o,
      localDir: ld,
      cc,
      ss,
      point: x,
      base,
      target,
      signal,
      props,
      spec,
    } = scene;
    const eye = pupil.o,
      a = u * slopeScale,
      b = v * slopeScale;
    for (let k = 0; k < 3; k++) d[k] = baseSlope[k] + a * right[k] + b * up[k] + pupil.shift[k];
    const inverse = 1 / sqrt(dot(d, d));
    for (let k = 0; k < 3; k++) d[k] *= inverse;

    let stop = Infinity,
      obstacle = null;
    for (const obj of props) {
      const t = hit(obj, eye, d);
      if (t < stop) {
        stop = t;
        obstacle = obj;
      }
    }
    if (obstacle) {
      for (let k = 0; k < 3; k++) x[k] = eye[k] + stop * d[k];
      shade(scene, obstacle, x, d, base, obstacle.color, props);
    } else {
      const bg = p.backdrop * (p.stripes && sin(160 * d[0]) < 0 ? 0.18 : 1);
      base[0] = base[1] = base[2] = bg;
    }
    o[0] = (eye[0] * cc + eye[1] * ss) / p.scale;
    o[1] = (eye[1] * cc - eye[0] * ss) / p.scale;
    o[2] = scene.foot + (eye[2] - scene.foot) / p.scale;
    ld[0] = d[0] * cc + d[1] * ss;
    ld[1] = d[1] * cc - d[0] * ss;
    ld[2] = d[2];
    let depth = Infinity,
      surface = null;
    for (const s of spec.reference) {
      const t = hit(s, o, ld);
      if (t < depth) {
        depth = t;
        surface = s;
      }
    }
    const visible = depth * p.scale < stop;
    let direct = false;
    target[0] = target[1] = target[2] = 0;
    signal[0] = signal[1] = signal[2] = 0;
    if (visible) {
      for (let k = 0; k < 3; k++) x[k] = o[k] + depth * ld[k];
      paint(surface, x, target);
      if (scene.w[0] > 0 && x[2] >= 0 && x[2] < o[2]) {
        const feed = -eye[2] / d[2],
          hx = eye[0] + feed * d[0],
          hy = eye[1] + feed * d[1];
        direct = feed <= stop + EPS && abs(hx) <= scene.w[0] && abs(hy) <= scene.w[1];
      }
      if (spec.lighting === "directional") shade(scene, surface, x, ld, target, target, spec.reference);
    }
    if (p.model === "volume") {
      if (scene.src.kind === "grid") grid(scene, o, ld, stop / p.scale, signal);
      else shells(scene, o, ld, stop / p.scale, signal);
    } else if (scene.panel) {
      panelColor(scene, eye, d, stop, signal);
    } else if (p.model === "ideal" || (p.model === "window" && direct)) {
      for (let k = 0; k < 3; k++) signal[k] = target[k];
    }
    const w = pupil.weight;
    for (let k = 0; k < 3; k++) {
      row[k] += w * (visible ? target[k] : base[k]);
      row[3 + k] += w * (base[k] + signal[k]);
      row[6 + k] += w * target[k];
      row[9 + k] += w * signal[k];
    }
    if (visible) row[12] += w;
    if (direct) row[13] += w;
    if (chief) {
      chief.reference = surface ? surface.name : null;
      chief.reference_mm = surface ? depth * p.scale : null;
      chief.physical = obstacle ? obstacle.name : null;
      chief.physical_mm = obstacle ? stop : null;
      chief.visible = visible;
      chief.direct = direct;
    }
  }

  function probe(scene, u, v) {
    const row = scene.row,
      chief = {};
    row.fill(0);
    sample(scene, u, v, scene.chief, row, chief);
    row.fill(0);
    for (const pupil of scene.pupils) sample(scene, u, v, pupil, row, null);
    const triplet = (k) => [row[k], row[k + 1], row[k + 2]];
    return {
      reference: triplet(0),
      candidate: triplet(3),
      target: triplet(6),
      signal: triplet(9),
      visible: row[12],
      direct: row[13],
      chief,
    };
  }

  function solve(job, p, quadrature, probes = job.probes_uv) {
    const scene = prepare(job, p, quadrature);
    return { eye_mm: scene.origin, probes: probes.map(([u, v]) => probe(scene, u, v)) };
  }

  function path(scene, u, v) {
    const row = scene.row,
      chief = {},
      segments = [];
    row.fill(0);
    scene.segments = segments;
    sample(scene, u, v, scene.chief, row, chief);
    scene.segments = null;
    for (const part of segments) {
      part.near *= scene.p.scale;
      part.far *= scene.p.scale;
      part.rgb = part.rgb.map((x) => x / scene.p.scale);
    }
    const { dir, origin, w } = scene;
    const t = chief.reference_mm,
      stop = chief.physical_mm ?? Infinity;
    const point = t === null ? null : add(origin, dir, t);
    const distance = point && point[2] >= 0 && point[2] < origin[2] ? -origin[2] / dir[2] : null;
    const aperture = distance === null ? null : add(origin, dir, distance);
    const miss = aperture
      ? Math.hypot(max(0, abs(aperture[0]) - w[0]), max(0, abs(aperture[1]) - w[1]))
      : null;
    let total = 0,
      behind = 0;
    for (const { near, far, rgb } of segments) {
      const amount = rgb[0] + rgb[1] + rgb[2];
      total += amount * (far - near);
      if (t !== null) behind += amount * max(0, far - max(t, near));
    }
    return {
      chief,
      point,
      aperture,
      distance,
      miss,
      segments,
      feedBlocked: distance !== null && distance > stop + EPS,
      behind: chief.visible && total > 0 ? behind / total : null,
      rgb: [row[9], row[10], row[11]],
    };
  }

  function render(scene, n, first, last, aa) {
    const pixels = new Float32Array((last - first) * n * 6);
    const row = scene.row,
      m = 1 / (aa * aa);
    let cursor = 0,
      energy = 0,
      sse = 0,
      visible = 0,
      direct = 0,
      outside = 0,
      total = 0;
    for (let y = first; y < last; y++)
      for (let x = 0; x < n; x++) {
        row.fill(0);
        for (let j = 0; j < aa; j++)
          for (let i = 0; i < aa; i++) {
            const u = (x + (i + 0.5) / aa) / n - 0.5,
              v = 0.5 - (y + (j + 0.5) / aa) / n;
            for (const pupil of scene.pupils) sample(scene, u, v, pupil, row, null);
          }
        for (let k = 0; k < 6; k++) pixels[cursor++] = row[k] * m;
        for (let k = 6; k < 9; k++) {
          const ref = row[k] * m,
            actual = row[k + 3] * m;
          energy += ref * ref;
          sse += (ref - actual) ** 2;
          total += actual;
          if (row[12] === 0) outside += actual;
        }
        visible += row[12] * m;
        direct += row[13] * m;
      }
    return { pixels, stats: [energy, sse, visible, direct, outside, total] };
  }

  function project(scene, point) {
    const q = add(point, scene.origin, -1),
      depth = -dot(q, scene.out);
    if (depth <= 0) return null;
    const p = scene.p,
      r = p.distance_mm / depth;
    return [
      0.5 + (r * dot(q, scene.right) + p.eye_offset_mm) / p.field_mm,
      0.5 - (r * dot(q, scene.up)) / p.field_mm,
    ];
  }
  return { prepare, probe, solve, path, render, project, unpack };
})();
if (typeof module !== "undefined" && module.exports) module.exports = Optics;
