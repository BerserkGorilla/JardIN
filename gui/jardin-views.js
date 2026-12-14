/*
 * JardIN educational viewer - drawing: map sections, a 3D view and small
 * charts.  Canvas 2D and SVG only, no libraries.
 */
(function (global) {
  'use strict';

  const J = (global.JardIN = global.JardIN || {});

  function css(name, fallback) {
    const v = getComputedStyle(document.documentElement).getPropertyValue(name).trim();
    return v || fallback;
  }

  function hexToRgb(hex) {
    const h = hex.replace('#', '');
    const full = h.length === 3 ? h.split('').map((c) => c + c).join('') : h;
    const n = parseInt(full, 16);
    return [(n >> 16) & 255, (n >> 8) & 255, n & 255];
  }

  function mix(a, b, t) {
    return [0, 1, 2].map((i) => Math.round(a[i] + (b[i] - a[i]) * t));
  }

  /* ------------------------------------------------------------------ */
  /* Colour scales                                                      */
  /* ------------------------------------------------------------------ */

  // One-hue sequential ramp (blue) and a blue <-> red diverging pair with
  // a neutral grey midpoint.  The low end follows the theme surface.
  const BLUE = ['#cce3fd', '#9dc8f7', '#6aabf1', '#338ced', '#2370cd', '#1757ac', '#0e3d7e'];
  const RED = ['#fde0dd', '#f8b4ad', '#f2847c', '#ec4647', '#c8302f', '#9e2324', '#741819'];

  function ramp(stops, n) {
    const rgb = stops.map(hexToRgb);
    const lut = new Uint8ClampedArray(n * 3);
    for (let i = 0; i < n; ++i) {
      const x = (i / (n - 1)) * (rgb.length - 1);
      const k = Math.min(rgb.length - 2, Math.floor(x));
      const c = mix(rgb[k], rgb[k + 1], x - k);
      lut.set(c, 3 * i);
    }
    return lut;
  }

  /**
   * A colour scale: {lut (256 x rgb), lo, hi, signed}.  `kind` is
   * "sequential", "grey" or "diverging"; values are clipped to [lo, hi].
   */
  J.colorScale = function (kind, lo, hi, dark) {
    let stops;
    if (kind === 'grey') {
      stops = dark ? ['#191919', '#ffffff'] : ['#ffffff', '#000000'];
    } else if (kind === 'diverging') {
      // negative blue, zero neutral grey, positive red; the poles stand out
      // from the surface (darker in light mode, brighter in dark mode)
      stops = dark
        ? [BLUE[1], BLUE[2], BLUE[3], BLUE[4], '#383838', RED[4], RED[3], RED[2], RED[1]]
        : [BLUE[6], BLUE[5], BLUE[4], BLUE[3], BLUE[1], '#efefef', RED[1], RED[3], RED[4], RED[5], RED[6]];
    } else {
      // one hue, from the surface (zero) to strong
      stops = dark
        ? ['#191919', '#0e3d7e', '#1757ac', '#2370cd', '#338ced', '#6aabf1', '#b6d5f8', '#ffffff']
        : ['#ffffff'].concat(BLUE);
    }
    return { lut: ramp(stops, 256), lo, hi, signed: kind === 'diverging' };
  };

  J.colorIndex = function (scale, value) {
    const t = (value - scale.lo) / (scale.hi - scale.lo || 1);
    return Math.max(0, Math.min(255, Math.round(t * 255)));
  };

  /** CSS gradient of a scale, for the legend bar. */
  J.scaleGradient = function (scale) {
    const parts = [];
    for (let i = 0; i <= 8; ++i) {
      const k = Math.round((i / 8) * 255) * 3;
      parts.push(`rgb(${scale.lut[k]},${scale.lut[k + 1]},${scale.lut[k + 2]}) ${(i / 8) * 100}%`);
    }
    return `linear-gradient(to right, ${parts.join(', ')})`;
  };

  /* ------------------------------------------------------------------ */
  /* Section geometry                                                   */
  /* ------------------------------------------------------------------ */

  // in-plane axes, normal axis and the angle between the in-plane axes
  const PLANES = {
    z: { axes: [0, 1], normal: 2, angle: 5 },
    y: { axes: [0, 2], normal: 1, angle: 4 },
    x: { axes: [1, 2], normal: 0, angle: 3 },
  };

  function cross(a, b) {
    return [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
  }

  /** Spacing (A) of the lattice planes normal to axis k. */
  J.planeSpacing = function (cell, k) {
    const m = J.orthogonalization(cell);
    const col = (j) => [m[0][j], m[1][j], m[2][j]];
    const others = [0, 1, 2].filter((j) => j !== k);
    const n = cross(col(others[0]), col(others[1]));
    const volume = Math.abs(m[0][0] * m[1][1] * m[2][2]);
    return volume / Math.hypot(n[0], n[1], n[2]);
  };

  /* ------------------------------------------------------------------ */
  /* Marching squares                                                   */
  /* ------------------------------------------------------------------ */

  const SEGMENTS = {
    1: [[3, 0]], 2: [[0, 1]], 3: [[3, 1]], 4: [[1, 2]], 6: [[0, 2]], 7: [[3, 2]],
    8: [[2, 3]], 9: [[0, 2]], 11: [[1, 2]], 12: [[1, 3]], 13: [[0, 1]], 14: [[3, 0]],
  };

  /**
   * Contour segments of a grid (values[i + n1 * j], i < n1, j < n2) at
   * `level`, in grid coordinates: [[x1, y1, x2, y2], ...].
   */
  J.contourSegments = function (values, n1, n2, level) {
    const out = [];
    const at = (i, j) => values[i + n1 * j];
    for (let j = 0; j + 1 < n2; ++j) {
      for (let i = 0; i + 1 < n1; ++i) {
        const v00 = at(i, j), v10 = at(i + 1, j), v11 = at(i + 1, j + 1), v01 = at(i, j + 1);
        const c = (v00 > level ? 1 : 0) | (v10 > level ? 2 : 0) | (v11 > level ? 4 : 0) | (v01 > level ? 8 : 0);
        if (c === 0 || c === 15) continue;
        const edge = (e) => {
          let t;
          switch (e) {
            case 0: t = (level - v00) / (v10 - v00); return [i + t, j];
            case 1: t = (level - v10) / (v11 - v10); return [i + 1, j + t];
            case 2: t = (level - v01) / (v11 - v01); return [i + t, j + 1];
            default: t = (level - v00) / (v01 - v00); return [i, j + t];
          }
        };
        let pairs = SEGMENTS[c];
        if (c === 5 || c === 10) {
          const centre = (v00 + v10 + v11 + v01) / 4 > level;
          pairs = (c === 5) === centre ? [[0, 1], [2, 3]] : [[3, 0], [1, 2]];
        }
        for (const [a, b] of pairs) {
          const p = edge(a), q = edge(b);
          out.push([p[0], p[1], q[0], q[1]]);
        }
      }
    }
    return out;
  };

  /* ------------------------------------------------------------------ */
  /* Section view                                                       */
  /* ------------------------------------------------------------------ */

  /**
   * One section of a map through the unit cell, drawn true to the cell
   * angle, with contours and the peaks near the section.
   */
  class SliceView {
    constructor(canvas, tooltip) {
      this.canvas = canvas;
      this.tooltip = tooltip;
      this.state = null;
      this.off = document.createElement('canvas');
      canvas.addEventListener('pointermove', (e) => this.hover(e));
      canvas.addEventListener('pointerleave', () => this.tooltip.hide());
    }

    /**
     * opts: {map, cell, peaks [{f: [x,y,z], label, color}], plane "x"|"y"|"z",
     *  index (grid section), scale (colour scale), contours (bool),
     *  contourStep (in map units), signed, thickness (A), smooth, labels,
     *  axisNames}
     */
    set(opts) {
      this.state = opts;
      this.draw();
    }

    layout() {
      const s = this.state;
      const plane = PLANES[s.plane];
      const cell = s.cell;
      const l1 = cell[plane.axes[0]], l2 = cell[plane.axes[1]];
      const angle = (cell[plane.angle] * Math.PI) / 180;
      const e1 = [l1, 0];
      const e2 = [l2 * Math.cos(angle), -l2 * Math.sin(angle)];
      const xs = [0, e1[0], e2[0], e1[0] + e2[0]];
      const ys = [0, e1[1], e2[1], e1[1] + e2[1]];
      const w = Math.max(...xs) - Math.min(...xs);
      const h = Math.max(...ys) - Math.min(...ys);
      const rect = this.canvas.getBoundingClientRect();
      const pad = { l: 34, r: 14, t: 14, b: 34 };
      const scale = Math.min((rect.width - pad.l - pad.r) / w, (rect.height - pad.t - pad.b) / h);
      const ox = pad.l + (rect.width - pad.l - pad.r - w * scale) / 2 - Math.min(...xs) * scale;
      const oy = pad.t + (rect.height - pad.t - pad.b - h * scale) / 2 - Math.min(...ys) * scale;
      return {
        plane, origin: [ox, oy],
        e1: [e1[0] * scale, e1[1] * scale],
        e2: [e2[0] * scale, e2[1] * scale],
        width: rect.width, height: rect.height,
      };
    }

    toScreen(g, f1, f2) {
      return [g.origin[0] + f1 * g.e1[0] + f2 * g.e2[0], g.origin[1] + f1 * g.e1[1] + f2 * g.e2[1]];
    }

    toFraction(g, x, y) {
      const dx = x - g.origin[0], dy = y - g.origin[1];
      const det = g.e1[0] * g.e2[1] - g.e1[1] * g.e2[0];
      return [(dx * g.e2[1] - dy * g.e2[0]) / det, (g.e1[0] * dy - g.e1[1] * dx) / det];
    }

    /** Fractional coordinates of a point of the section. */
    point(g, f1, f2) {
      const s = this.state;
      const f = [0, 0, 0];
      f[g.plane.axes[0]] = f1;
      f[g.plane.axes[1]] = f2;
      f[g.plane.normal] = this.sectionFraction();
      return f;
    }

    sectionFraction() {
      const s = this.state;
      const k = PLANES[s.plane].normal;
      return (s.index + s.map.start[k]) / s.map.sampling[k];
    }

    draw() {
      const canvas = this.canvas;
      const ratio = global.devicePixelRatio || 1;
      const rect = canvas.getBoundingClientRect();
      canvas.width = Math.max(1, Math.round(rect.width * ratio));
      canvas.height = Math.max(1, Math.round(rect.height * ratio));
      const ctx = canvas.getContext('2d');
      ctx.setTransform(ratio, 0, 0, ratio, 0, 0);
      ctx.clearRect(0, 0, rect.width, rect.height);
      const s = this.state;
      if (!s || !s.map) return;
      const g = this.layout();
      this.geometry = g;
      const map = s.map;
      const [a1, a2] = g.plane.axes;
      const k3 = g.plane.normal;
      const n1 = map.size[a1], n2 = map.size[a2];

      // the section, one more row/column so that it closes the cell
      const values = new Float32Array((n1 + 1) * (n2 + 1));
      const idx = [0, 0, 0];
      idx[k3] = ((s.index % map.size[k3]) + map.size[k3]) % map.size[k3];
      for (let j = 0; j <= n2; ++j) {
        idx[a2] = j % n2;
        for (let i = 0; i <= n1; ++i) {
          idx[a1] = i % n1;
          values[i + (n1 + 1) * j] =
            map.data[idx[0] + map.size[0] * (idx[1] + map.size[1] * idx[2])];
        }
      }
      this.values = values;

      // image: pixel (i, j) is grid point (i, j); drawn so that pixel
      // centres fall on the grid points, clipped to the cell
      const off = this.off;
      off.width = n1 + 1;
      off.height = n2 + 1;
      const octx = off.getContext('2d');
      const image = octx.createImageData(n1 + 1, n2 + 1);
      for (let k = 0; k < values.length; ++k) {
        const c = 3 * J.colorIndex(s.scale, values[k]);
        image.data[4 * k] = s.scale.lut[c];
        image.data[4 * k + 1] = s.scale.lut[c + 1];
        image.data[4 * k + 2] = s.scale.lut[c + 2];
        image.data[4 * k + 3] = 255;
      }
      octx.putImageData(image, 0, 0);

      ctx.save();
      ctx.beginPath();
      const corners = [[0, 0], [1, 0], [1, 1], [0, 1]].map(([u, v]) => this.toScreen(g, u, v));
      ctx.moveTo(corners[0][0], corners[0][1]);
      for (const c of corners.slice(1)) ctx.lineTo(c[0], c[1]);
      ctx.closePath();
      ctx.clip();
      ctx.setTransform(
        (ratio * g.e1[0]) / n1, (ratio * g.e1[1]) / n1,
        (ratio * g.e2[0]) / n2, (ratio * g.e2[1]) / n2,
        ratio * g.origin[0], ratio * g.origin[1]
      );
      ctx.imageSmoothingEnabled = Boolean(s.smooth);
      ctx.drawImage(off, -0.5, -0.5);
      ctx.setTransform(ratio, 0, 0, ratio, 0, 0);

      // contours
      if (s.contours && s.contourStep > 0) {
        const ink = css('--ink', '#191919');
        const levels = [];
        for (let k = 1; k <= 24; ++k) {
          const level = k * s.contourStep;
          if (level < map.max) levels.push(level);
          if (s.signed && -level > map.min) levels.push(-level);
        }
        ctx.lineWidth = 0.8;
        ctx.strokeStyle = ink;
        ctx.globalAlpha = 0.55;
        for (const level of levels) {
          ctx.setLineDash(level < 0 ? [3, 3] : []);
          ctx.beginPath();
          for (const seg of J.contourSegments(values, n1 + 1, n2 + 1, level)) {
            const p = this.toScreen(g, seg[0] / n1, seg[1] / n2);
            const q = this.toScreen(g, seg[2] / n1, seg[3] / n2);
            ctx.moveTo(p[0], p[1]);
            ctx.lineTo(q[0], q[1]);
          }
          ctx.stroke();
        }
        ctx.setLineDash([]);
        ctx.globalAlpha = 1;
      }
      ctx.restore();

      // cell outline and axes
      const axisInk = css('--ink-2', '#666666');
      ctx.strokeStyle = css('--axis', '#c2c2c2');
      ctx.lineWidth = 1;
      ctx.beginPath();
      ctx.moveTo(corners[0][0], corners[0][1]);
      for (const c of corners.slice(1)) ctx.lineTo(c[0], c[1]);
      ctx.closePath();
      ctx.stroke();
      ctx.fillStyle = axisInk;
      ctx.font = '11px system-ui, -apple-system, "Segoe UI", sans-serif';
      const names = s.axisNames || ['x', 'y', 'z'];
      for (const t of [0, 0.5, 1]) {
        const p = this.toScreen(g, t, 0);
        ctx.textAlign = 'center';
        ctx.textBaseline = 'top';
        ctx.fillText(String(t), p[0], p[1] + 5);
        const q = this.toScreen(g, 0, t);
        ctx.textAlign = 'right';
        ctx.textBaseline = 'middle';
        if (t > 0) ctx.fillText(String(t), q[0] - 6, q[1]);
      }
      const end1 = this.toScreen(g, 1, 0);
      const end2 = this.toScreen(g, 0, 1);
      ctx.font = 'italic 12px system-ui, -apple-system, "Segoe UI", sans-serif';
      ctx.textAlign = 'left';
      ctx.textBaseline = 'top';
      ctx.fillText(names[a1], end1[0] + 6, end1[1] + 4);
      ctx.textAlign = 'right';
      ctx.textBaseline = 'bottom';
      ctx.fillText(names[a2], end2[0] - 6, end2[1] - 2);

      // peaks close to the section
      this.shown = [];
      const spacing = J.planeSpacing(s.cell, k3);
      const section = this.sectionFraction();
      for (const p of s.peaks || []) {
        let d = p.f[k3] - section;
        d -= Math.round(d);
        const distance = Math.abs(d) * spacing;
        if (distance > s.thickness) continue;
        const u = p.f[a1] - Math.floor(p.f[a1]);
        const v = p.f[a2] - Math.floor(p.f[a2]);
        const [x, y] = this.toScreen(g, u, v);
        const alpha = 1 - 0.6 * (distance / Math.max(s.thickness, 1e-6));
        ctx.globalAlpha = alpha;
        ctx.beginPath();
        ctx.arc(x, y, 6, 0, 2 * Math.PI);
        if (p.deleted) {
          // left out of the mask: hollow and dashed
          ctx.setLineDash([2, 2]);
          ctx.lineWidth = 1.5;
          ctx.strokeStyle = css('--ink-2', '#666666');
          ctx.stroke();
          ctx.setLineDash([]);
        } else {
          ctx.fillStyle = p.color || 'rgba(255,255,255,0.85)';
          ctx.fill();
          ctx.lineWidth = 1.5;
          ctx.strokeStyle = css('--ink', '#191919');
          ctx.stroke();
        }
        if (s.labels) {
          ctx.font = '11px system-ui, -apple-system, "Segoe UI", sans-serif';
          ctx.textAlign = 'left';
          ctx.textBaseline = 'bottom';
          ctx.lineWidth = 3;
          ctx.strokeStyle = css('--surface', '#ffffff');
          ctx.strokeText(p.label, x + 7, y - 4);
          ctx.fillStyle = css('--ink', '#191919');
          ctx.fillText(p.label, x + 7, y - 4);
        }
        ctx.globalAlpha = 1;
        this.shown.push({ x, y, peak: p, distance });
      }
    }

    hover(event) {
      const s = this.state;
      if (!s || !s.map || !this.geometry) return;
      const rect = this.canvas.getBoundingClientRect();
      const x = event.clientX - rect.left, y = event.clientY - rect.top;
      const g = this.geometry;
      let near = null;
      for (const p of this.shown || []) {
        const d = Math.hypot(p.x - x, p.y - y);
        if (d < 10 && (!near || d < near.d)) near = Object.assign({ d }, p);
      }
      const [f1, f2] = this.toFraction(g, x, y);
      if (!near && (f1 < 0 || f1 > 1 || f2 < 0 || f2 > 1)) {
        this.tooltip.hide();
        return;
      }
      const names = s.axisNames || ['x', 'y', 'z'];
      let html;
      if (near) {
        const p = near.peak;
        html =
          `<b>${J.escapeHtml(p.label)}</b><br>${names[0]} ${p.f[0].toFixed(3)}, ${names[1]} ${p.f[1].toFixed(3)}, ` +
          `${names[2]} ${p.f[2].toFixed(3)}<br>${J.escapeHtml(p.detail || '')}` +
          `<br><span class="muted">${near.distance.toFixed(2)} A from the section</span>`;
      } else {
        const f = this.point(g, f1, f2);
        const value = J.mapSample(s.map, f[0], f[1], f[2]);
        html =
          `${names[0]} ${f[0].toFixed(3)}, ${names[1]} ${f[1].toFixed(3)}, ${names[2]} ${f[2].toFixed(3)}` +
          `<br>value <b>${J.formatNumber(value)}</b> (${(value / (s.map.rms || 1)).toFixed(1)} rms)`;
      }
      this.tooltip.show(html, event.clientX, event.clientY);
    }
  }
  J.SliceView = SliceView;

  /* ------------------------------------------------------------------ */
  /* 3D view                                                            */
  /* ------------------------------------------------------------------ */

  function matMul(a, b) {
    const r = [[0, 0, 0], [0, 0, 0], [0, 0, 0]];
    for (let i = 0; i < 3; ++i)
      for (let j = 0; j < 3; ++j)
        r[i][j] = a[i][0] * b[0][j] + a[i][1] * b[1][j] + a[i][2] * b[2][j];
    return r;
  }

  function rotationX(t) {
    const c = Math.cos(t), s = Math.sin(t);
    return [[1, 0, 0], [0, c, -s], [0, s, c]];
  }

  function rotationY(t) {
    const c = Math.cos(t), s = Math.sin(t);
    return [[c, 0, s], [0, 1, 0], [-s, 0, c]];
  }

  const VIEWS = {
    a: [[0, 1, 0], [0, 0, 1], [1, 0, 0]],
    b: [[0, 0, 1], [1, 0, 0], [0, 1, 0]],
    c: [[1, 0, 0], [0, 1, 0], [0, 0, 1]],
  };

  /**
   * Orthographic 3D view (slight perspective) of the cell, the map above
   * a threshold as a point cloud, and atoms or peaks as balls and sticks.
   * Drag to rotate, wheel to zoom, double-click to reset.
   */
  class View3D {
    constructor(canvas, tooltip) {
      this.canvas = canvas;
      this.tooltip = tooltip;
      this.rotation = matMul(rotationX(-0.45), rotationY(0.6));
      this.zoom = 1;
      this.points = [];
      this.atoms = [];
      this.bonds = [];
      this.dashed = [];
      this.cell = null;
      this.pending = false;
      let drag = null;
      canvas.addEventListener('pointerdown', (e) => {
        drag = { x: e.clientX, y: e.clientY };
        canvas.setPointerCapture(e.pointerId);
      });
      canvas.addEventListener('pointerup', () => (drag = null));
      canvas.addEventListener('pointermove', (e) => {
        if (drag) {
          const dx = e.clientX - drag.x, dy = e.clientY - drag.y;
          drag = { x: e.clientX, y: e.clientY };
          this.rotation = matMul(matMul(rotationY(dx * 0.01), rotationX(dy * 0.01)), this.rotation);
          this.tooltip.hide();
          this.request();
        } else {
          this.hover(e);
        }
      });
      canvas.addEventListener('pointerleave', () => this.tooltip.hide());
      canvas.addEventListener(
        'wheel',
        (e) => {
          e.preventDefault();
          this.zoom = Math.max(0.3, Math.min(8, this.zoom * Math.exp(-e.deltaY * 0.0015)));
          this.request();
        },
        { passive: false }
      );
      canvas.addEventListener('dblclick', () => {
        this.rotation = matMul(rotationX(-0.45), rotationY(0.6));
        this.zoom = 1;
        this.request();
      });
    }

    viewAlong(axis) {
      this.rotation = VIEWS[axis].map((row) => row.slice());
      this.request();
    }

    /**
     * opts: {cell, map, threshold (map units), scale (colour scale),
     *  showMap, atoms [{f, label, element, color, radius, copy}],
     *  bonds (bool), links [[i, j]] (atom indices, dashed when not bonded),
     *  showLabels, centre ("cell" | "atoms")}
     */
    set(opts) {
      this.opts = opts;
      const m = J.orthogonalization(opts.cell);
      this.matrix = m;
      this.cellCorners = [];
      for (const i of [0, 1]) for (const j of [0, 1]) for (const k of [0, 1])
        this.cellCorners.push(J.toCartesian(m, [i, j, k]));
      // map points
      this.points = [];
      if (opts.map && opts.showMap) {
        const map = opts.map;
        const [nx, ny, nz] = map.size;
        const list = [];
        let k = 0;
        for (let iz = 0; iz < nz; ++iz)
          for (let iy = 0; iy < ny; ++iy)
            for (let ix = 0; ix < nx; ++ix, ++k) {
              const v = map.data[k];
              if (v >= opts.threshold) list.push(k);
            }
        list.sort((p, q) => map.data[q] - map.data[p]);
        const keep = list.slice(0, 30000);
        this.truncated = list.length > keep.length;
        for (const k2 of keep) {
          const ix = k2 % nx, iy = Math.floor(k2 / nx) % ny, iz = Math.floor(k2 / (nx * ny));
          const f = [
            (ix + map.start[0]) / map.sampling[0],
            (iy + map.start[1]) / map.sampling[1],
            (iz + map.start[2]) / map.sampling[2],
          ];
          const c = 3 * J.colorIndex(opts.scale, map.data[k2]);
          this.points.push({
            p: J.toCartesian(m, f),
            color: `rgb(${opts.scale.lut[c]},${opts.scale.lut[c + 1]},${opts.scale.lut[c + 2]})`,
          });
        }
        this.pointSize = Math.min(...[0, 1, 2].map((a) => opts.cell[a] / map.sampling[a]));
      }
      // atoms and bonds
      this.atoms = (opts.atoms || []).map((a) => Object.assign({ p: J.toCartesian(m, a.f) }, a));
      this.bonds = [];
      if (opts.bonds) {
        const n = this.atoms.length;
        for (let i = 0; i < n; ++i)
          for (let j = i + 1; j < n; ++j) {
            const a = this.atoms[i], b = this.atoms[j];
            if (a.deleted || b.deleted) continue;
            const d = Math.hypot(a.p[0] - b.p[0], a.p[1] - b.p[1], a.p[2] - b.p[2]);
            if (d > 0.5 && d < a.radius + b.radius + 0.45) this.bonds.push([i, j]);
          }
      }
      const bonded = new Set(this.bonds.map(([i, j]) => `${Math.min(i, j)}-${Math.max(i, j)}`));
      this.dashed = (opts.links || []).filter(
        ([i, j]) => this.atoms[i] && this.atoms[j] && !bonded.has(`${Math.min(i, j)}-${Math.max(i, j)}`)
      );
      // centre of rotation
      if (opts.centre === 'atoms' && this.atoms.length > 0) {
        const c = [0, 0, 0];
        for (const a of this.atoms) for (let k = 0; k < 3; ++k) c[k] += a.p[k] / this.atoms.length;
        this.centre = c;
      } else {
        this.centre = J.toCartesian(m, [0.5, 0.5, 0.5]);
      }
      // zoom to the cell, or to the molecule when centred on the atoms
      const extent = (points) =>
        Math.max(...points.map((p) => Math.hypot(p[0] - this.centre[0], p[1] - this.centre[1], p[2] - this.centre[2])));
      this.span =
        opts.centre === 'atoms' && this.atoms.length > 0
          ? Math.max(4, 1.25 * extent(this.atoms.filter((a) => !a.copy).map((a) => a.p)) + 1.5)
          : extent(this.cellCorners);
      this.request();
    }

    request() {
      if (this.pending) return;
      this.pending = true;
      global.requestAnimationFrame(() => {
        this.pending = false;
        this.draw();
      });
    }

    project(p, g) {
      const r = this.rotation;
      const x = p[0] - this.centre[0], y = p[1] - this.centre[1], z = p[2] - this.centre[2];
      const rx = r[0][0] * x + r[0][1] * y + r[0][2] * z;
      const ry = r[1][0] * x + r[1][1] * y + r[1][2] * z;
      const rz = r[2][0] * x + r[2][1] * y + r[2][2] * z;
      // mild perspective; points far in front of a zoomed-in molecule are capped
      const perspective = (4 * this.span) / Math.max(4 * this.span - rz, this.span);
      return [g.cx + rx * g.scale * perspective, g.cy - ry * g.scale * perspective, rz, perspective];
    }

    draw() {
      const canvas = this.canvas;
      const ratio = global.devicePixelRatio || 1;
      const rect = canvas.getBoundingClientRect();
      canvas.width = Math.max(1, Math.round(rect.width * ratio));
      canvas.height = Math.max(1, Math.round(rect.height * ratio));
      const ctx = canvas.getContext('2d');
      ctx.setTransform(ratio, 0, 0, ratio, 0, 0);
      ctx.clearRect(0, 0, rect.width, rect.height);
      if (!this.opts) return;
      const g = {
        cx: rect.width / 2, cy: rect.height / 2,
        scale: (this.zoom * 0.46 * Math.min(rect.width, rect.height)) / this.span,
      };
      this.g = g;
      const ink = css('--ink', '#191919');
      const axisInk = css('--ink-2', '#666666');

      // cell edges
      const corners = this.cellCorners.map((p) => this.project(p, g));
      ctx.strokeStyle = css('--axis', '#c2c2c2');
      ctx.lineWidth = 1;
      ctx.beginPath();
      for (let i = 0; i < 8; ++i)
        for (const bit of [1, 2, 4]) {
          const j = i | bit;
          if (j === i) continue;
          ctx.moveTo(corners[i][0], corners[i][1]);
          ctx.lineTo(corners[j][0], corners[j][1]);
        }
      ctx.stroke();
      ctx.fillStyle = axisInk;
      ctx.font = 'italic 12px system-ui, -apple-system, "Segoe UI", sans-serif';
      ctx.textAlign = 'center';
      ctx.textBaseline = 'middle';
      ctx.fillText('O', corners[0][0] - 8, corners[0][1] + 8);
      [['a', 4], ['b', 2], ['c', 1]].forEach(([name, k]) => {
        const p = corners[k];
        ctx.fillText(name, p[0] + (p[0] - corners[0][0]) * 0.06, p[1] + (p[1] - corners[0][1]) * 0.06);
      });

      // everything with depth, back to front
      const items = [];
      const size = Math.max(1.2, this.pointSize * g.scale * 0.75 || 2);
      for (const pt of this.points) {
        const q = this.project(pt.p, g);
        items.push({ z: q[2], kind: 0, q, color: pt.color });
      }
      const projected = this.atoms.map((a) => this.project(a.p, g));
      this.projected = projected;
      this.atoms.forEach((a, i) => items.push({ z: projected[i][2], kind: 2, i }));
      for (const [i, j] of this.bonds) {
        items.push({ z: (projected[i][2] + projected[j][2]) / 2 - 0.01, kind: 1, i, j });
      }
      items.sort((p, q) => p.z - q.z);

      const bondWidth = Math.max(1.5, 0.16 * g.scale);
      for (const it of items) {
        if (it.kind === 0) {
          ctx.globalAlpha = 0.5;
          ctx.fillStyle = it.color;
          const s = size * it.q[3];
          ctx.fillRect(it.q[0] - s / 2, it.q[1] - s / 2, s, s);
        } else if (it.kind === 1) {
          const a = projected[it.i], b = projected[it.j];
          const A = this.atoms[it.i], B = this.atoms[it.j];
          const mx = (a[0] + b[0]) / 2, my = (a[1] + b[1]) / 2;
          ctx.globalAlpha = A.copy || B.copy ? 0.35 : 1;
          ctx.lineCap = 'round';
          ctx.strokeStyle = ink;
          ctx.lineWidth = bondWidth + 2;
          ctx.beginPath();
          ctx.moveTo(a[0], a[1]);
          ctx.lineTo(b[0], b[1]);
          ctx.stroke();
          ctx.lineWidth = bondWidth;
          ctx.strokeStyle = A.color;
          ctx.beginPath();
          ctx.moveTo(a[0], a[1]);
          ctx.lineTo(mx, my);
          ctx.stroke();
          ctx.strokeStyle = B.color;
          ctx.beginPath();
          ctx.moveTo(mx, my);
          ctx.lineTo(b[0], b[1]);
          ctx.stroke();
        } else {
          const a = this.atoms[it.i];
          const q = projected[it.i];
          const r = Math.max(2.5, a.radius * 0.42 * g.scale * q[3]);
          ctx.globalAlpha = a.deleted ? 0.3 : a.copy ? 0.35 : 1;
          const grad = ctx.createRadialGradient(q[0] - r / 3, q[1] - r / 3, r / 6, q[0], q[1], r);
          const rgb = hexToRgb(a.color);
          grad.addColorStop(0, `rgb(${mix(rgb, [255, 255, 255], 0.55).join(',')})`);
          grad.addColorStop(0.7, a.color);
          grad.addColorStop(1, `rgb(${mix(rgb, [0, 0, 0], 0.35).join(',')})`);
          ctx.fillStyle = grad;
          ctx.beginPath();
          ctx.arc(q[0], q[1], r, 0, 2 * Math.PI);
          ctx.fill();
          ctx.lineWidth = 1;
          ctx.strokeStyle = ink;
          ctx.stroke();
          q.r = r;
        }
      }
      ctx.globalAlpha = 1;

      // structure-building links that are not bonds
      ctx.setLineDash([4, 4]);
      ctx.strokeStyle = ink;
      ctx.lineWidth = 1.2;
      for (const [i, j] of this.dashed) {
        const a = projected[i], b = projected[j];
        ctx.beginPath();
        ctx.moveTo(a[0], a[1]);
        ctx.lineTo(b[0], b[1]);
        ctx.stroke();
      }
      ctx.setLineDash([]);

      if (this.opts.showLabels) {
        ctx.font = '11px system-ui, -apple-system, "Segoe UI", sans-serif';
        ctx.textAlign = 'left';
        ctx.textBaseline = 'bottom';
        this.atoms.forEach((a, i) => {
          if (a.copy) return;
          const q = projected[i];
          ctx.lineWidth = 3;
          ctx.strokeStyle = css('--surface', '#ffffff');
          ctx.strokeText(a.label, q[0] + (q.r || 4), q[1] - 2);
          ctx.fillStyle = ink;
          ctx.fillText(a.label, q[0] + (q.r || 4), q[1] - 2);
        });
      }
    }

    hover(event) {
      if (!this.projected) return;
      const rect = this.canvas.getBoundingClientRect();
      const x = event.clientX - rect.left, y = event.clientY - rect.top;
      let best = null;
      this.projected.forEach((q, i) => {
        const d = Math.hypot(q[0] - x, q[1] - y);
        if (d <= Math.max(6, q.r || 0) && (!best || q[2] > best.z)) best = { i, z: q[2] };
      });
      if (!best) {
        this.tooltip.hide();
        return;
      }
      const a = this.atoms[best.i];
      this.tooltip.show(
        `<b>${J.escapeHtml(a.label)}</b>${a.copy ? ' (symmetry copy)' : ''}<br>` +
          `${a.f.map((v) => v.toFixed(3)).join(', ')}${a.detail ? '<br>' + J.escapeHtml(a.detail) : ''}`,
        event.clientX, event.clientY
      );
    }
  }
  J.View3D = View3D;

  /* ------------------------------------------------------------------ */
  /* Small charts                                                       */
  /* ------------------------------------------------------------------ */

  J.formatNumber = function (v, digits) {
    if (typeof v !== 'number' || !Number.isFinite(v)) return String(v);
    if (Number.isInteger(v)) return String(v);
    const a = Math.abs(v);
    const d = digits !== undefined ? digits : a >= 100 ? 1 : a >= 1 ? 3 : 4;
    return v.toFixed(d);
  };

  function niceTicks(lo, hi, count) {
    const span = hi - lo || Math.abs(hi) || 1;
    const step0 = span / count;
    const mag = Math.pow(10, Math.floor(Math.log10(step0)));
    const step = [1, 2, 2.5, 5, 10].map((m) => m * mag).find((s) => s >= step0);
    const ticks = [];
    for (let t = Math.ceil(lo / step) * step; t <= hi + step * 1e-6; t += step) ticks.push(+t.toFixed(10));
    return ticks;
  }

  /**
   * Line chart (one series) as SVG with a hover crosshair.
   * opts: {title, xLabel, points [{x, y, label, hollow}], current (x to mark),
   *  yMin (default from data), format(y), onSelect(x),
   *  divider {x, label}: a dashed vertical line, e.g. the data limit}
   * Points with `hollow` are drawn as open markers (e.g. computed values
   * beyond the data).
   */
  J.lineChart = function (container, opts, tooltip) {
    const W = 360, H = 180, pad = { l: 46, r: 14, t: 12, b: 32 };
    const pts = opts.points;
    const xs = pts.map((p) => p.x), ys = pts.map((p) => p.y);
    const x0 = Math.min(...xs), x1 = Math.max(...xs);
    let y0 = opts.yMin !== undefined ? opts.yMin : Math.min(...ys);
    let y1 = Math.max(...ys);
    if (y1 === y0) { y1 += Math.abs(y1) * 0.1 || 1; y0 -= Math.abs(y0) * 0.1 || 0; }
    const yt = niceTicks(y0, y1, 4);
    y0 = Math.min(y0, yt[0]);
    y1 = Math.max(y1, yt[yt.length - 1]);
    const X = (x) => pad.l + ((x - x0) / (x1 - x0 || 1)) * (W - pad.l - pad.r);
    const Y = (y) => H - pad.b - ((y - y0) / (y1 - y0 || 1)) * (H - pad.t - pad.b);
    const fmt = opts.format || ((v) => J.formatNumber(v));
    const ns = 'http://www.w3.org/2000/svg';
    const svg = document.createElementNS(ns, 'svg');
    svg.setAttribute('viewBox', `0 0 ${W} ${H}`);
    svg.setAttribute('class', 'chart');
    svg.setAttribute('role', 'img');
    svg.setAttribute('aria-label', opts.title);
    const el = (name, attrs, text) => {
      const e = document.createElementNS(ns, name);
      for (const [k, v] of Object.entries(attrs)) e.setAttribute(k, v);
      if (text !== undefined) e.textContent = text;
      svg.appendChild(e);
      return e;
    };
    for (const t of yt) {
      el('line', { x1: pad.l, x2: W - pad.r, y1: Y(t), y2: Y(t), class: 'grid' });
      el('text', { x: pad.l - 6, y: Y(t), class: 'tick', 'text-anchor': 'end', 'dominant-baseline': 'middle' }, fmt(t));
    }
    el('line', { x1: pad.l, x2: W - pad.r, y1: H - pad.b, y2: H - pad.b, class: 'baseline' });
    // at most about 10 x labels; always the first and the last
    const every = Math.max(1, Math.ceil(pts.length / 10));
    pts.forEach((p, i) => {
      const lastLabel = i === pts.length - 1;
      if (i % every !== 0 && !lastLabel) return;
      if (lastLabel && i % every !== 0 && i % every <= every / 2) return; // too close to the previous label
      el('text', { x: X(p.x), y: H - pad.b + 14, class: 'tick', 'text-anchor': 'middle' }, String(p.x));
    });
    el('text', { x: (pad.l + W - pad.r) / 2, y: H - 3, class: 'axis-title', 'text-anchor': 'middle' }, opts.xLabel);
    if (opts.divider) {
      const dx = X(opts.divider.x);
      el('line', { x1: dx, x2: dx, y1: pad.t, y2: H - pad.b, class: 'divider' });
      if (opts.divider.label) {
        el('text', { x: dx - 4, y: pad.t + 8, class: 'divider-label', 'text-anchor': 'end' }, opts.divider.label);
      }
    }
    el('path', {
      d: pts.map((p, i) => `${i ? 'L' : 'M'}${X(p.x)},${Y(p.y)}`).join(''),
      class: 'series',
    });
    for (const p of pts) {
      el('circle', {
        cx: X(p.x), cy: Y(p.y), r: p.x === opts.current ? 5.5 : 4,
        class: (p.x === opts.current ? 'marker current' : 'marker') + (p.hollow ? ' hollow' : ''),
      });
    }
    const cross = el('line', { y1: pad.t, y2: H - pad.b, class: 'crosshair', visibility: 'hidden' });
    const hit = el('rect', { x: pad.l, y: 0, width: W - pad.l - pad.r, height: H - pad.b, class: 'hit' });
    const nearest = (event) => {
      const box = svg.getBoundingClientRect();
      const x = ((event.clientX - box.left) / box.width) * W;
      let best = pts[0];
      for (const p of pts) if (Math.abs(X(p.x) - x) < Math.abs(X(best.x) - x)) best = p;
      return best;
    };
    hit.addEventListener('pointermove', (event) => {
      const p = nearest(event);
      cross.setAttribute('x1', X(p.x));
      cross.setAttribute('x2', X(p.x));
      cross.setAttribute('visibility', 'visible');
      tooltip.show(`${opts.xLabel} ${p.x}<br><b>${fmt(p.y)}</b>${p.label ? '<br>' + p.label : ''}`, event.clientX, event.clientY);
    });
    hit.addEventListener('pointerleave', () => {
      cross.setAttribute('visibility', 'hidden');
      tooltip.hide();
    });
    if (opts.onSelect) {
      hit.style.cursor = 'pointer';
      hit.addEventListener('click', (event) => opts.onSelect(nearest(event).x));
    }
    const figure = document.createElement('figure');
    figure.className = 'chart-figure';
    const caption = document.createElement('figcaption');
    caption.textContent = opts.title;
    figure.appendChild(caption);
    figure.appendChild(svg);
    container.appendChild(figure);
    return figure;
  };

  /** Horizontal bars (one series) in HTML: rows [{label, value, note}]. */
  J.barList = function (container, rows, opts) {
    const max = opts.max !== undefined ? opts.max : Math.max(...rows.map((r) => Math.abs(r.value)), 1e-9);
    const list = document.createElement('div');
    list.className = 'bars';
    for (const r of rows) {
      const row = document.createElement('div');
      row.className = 'bar-row';
      const label = document.createElement('span');
      label.className = 'bar-label';
      label.textContent = r.label;
      const track = document.createElement('span');
      track.className = 'bar-track';
      const fill = document.createElement('span');
      fill.className = 'bar-fill';
      fill.style.width = `${Math.max(0, Math.min(1, r.value / max)) * 100}%`;
      track.appendChild(fill);
      const value = document.createElement('span');
      value.className = 'bar-value';
      value.textContent = (opts.format || J.formatNumber)(r.value);
      row.append(label, track, value);
      if (r.note) row.title = r.note;
      list.appendChild(row);
    }
    container.appendChild(list);
    return list;
  };
})(window);
