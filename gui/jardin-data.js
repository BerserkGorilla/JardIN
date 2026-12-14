/*
 * JardIN educational viewer - data layer.
 *
 * Reads a <name>_steps folder written by `main.py --educational`:
 *   steps.json          manifest {format "jardin-steps", version, method,
 *                       source, cell, symmetry_operations, steps[]}
 *   NN_<name>.ccp4.gz   one gzip-compressed CCP4/MRC map per map step
 *
 * Also decides which solution method produced the steps and groups the
 * steps into that method's tabs.  No DOM access here: everything is plain
 * functions on JardIN.*, so the logic can be tested on its own
 * (gui/tests/test.html).
 *
 * Classic script (not an ES module) so that index.html also works when
 * opened directly from disk (file://), where browsers refuse modules.
 */
(function (global) {
  'use strict';

  const J = (global.JardIN = global.JardIN || {});

  /* ------------------------------------------------------------------ */
  /* File sources: where steps.json and the maps come from              */
  /* ------------------------------------------------------------------ */

  function basename(path) {
    const i = path.lastIndexOf('/');
    return i < 0 ? path : path.slice(i + 1);
  }

  function dirname(path) {
    const i = path.lastIndexOf('/');
    return i < 0 ? '' : path.slice(0, i);
  }

  /**
   * Source over File objects from a folder picker, a multi-file picker or a
   * dropped folder.  `files` is an array of {file, path}.  The steps folder
   * is the one holding the shallowest steps.json.
   */
  J.sourceFromFiles = function (files) {
    const entries = files.map((e) => ({
      file: e.file,
      path: String(e.path || e.file.name).replace(/\\/g, '/'),
    }));
    const manifests = entries
      .filter((e) => basename(e.path) === 'steps.json')
      .sort((a, b) => a.path.split('/').length - b.path.split('/').length);
    if (manifests.length === 0) {
      throw new Error(
        'No steps.json among the selected files. Choose the <name>_steps ' +
          'folder written by "python main.py ... --method direct --educational".'
      );
    }
    const folder = dirname(manifests[0].path);
    const byName = new Map();
    for (const e of entries) {
      if (dirname(e.path) === folder) byName.set(basename(e.path), e.file);
    }
    function get(name) {
      const file = byName.get(name);
      if (!file) throw new Error(`File "${name}" is not in the selected folder.`);
      return file;
    }
    return {
      label: folder || 'selected files',
      has: (name) => byName.has(name),
      text: async (name) => get(name).text(),
      bytes: async (name) => new Uint8Array(await get(name).arrayBuffer()),
    };
  };

  /** XMLHttpRequest rather than fetch: it also reads file:// URLs where the
   *  browser allows it (fetch never does). */
  function request(url, type) {
    return new Promise((resolve, reject) => {
      const xhr = new XMLHttpRequest();
      xhr.open('GET', url);
      xhr.responseType = type;
      xhr.onload = () => {
        // status 0 is a successful file:// read
        if (xhr.status === 0 || (xhr.status >= 200 && xhr.status < 300)) {
          resolve(xhr.response);
        } else {
          reject(new Error(`${url}: HTTP ${xhr.status}`));
        }
      };
      xhr.onerror = () =>
        reject(
          new Error(
            `Cannot read ${url}. Serve the folders over HTTP (python -m ` +
              'http.server) or use "Open steps folder" instead.'
          )
        );
      xhr.send();
    });
  }

  /** Source over a URL of the steps folder (index.html?steps=<url>). */
  J.sourceFromUrl = function (base) {
    let folder = String(base);
    if (!folder.endsWith('/')) folder += '/';
    const root = new URL(folder, global.location ? global.location.href : undefined);
    return {
      label: folder,
      has: () => true,
      text: async (name) => request(new URL(name, root).href, 'text'),
      bytes: async (name) =>
        new Uint8Array(await request(new URL(name, root).href, 'arraybuffer')),
    };
  };

  /** Text for innerHTML (labels come from the files). */
  J.escapeHtml = function (text) {
    return String(text).replace(/[&<>"']/g, (c) =>
      ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#39;' })[c]);
  };

  /* ------------------------------------------------------------------ */
  /* gzip and CCP4 maps                                                 */
  /* ------------------------------------------------------------------ */

  /** Decompresses gzip data (returns other data unchanged). */
  J.gunzip = async function (bytes) {
    if (!(bytes.length > 2 && bytes[0] === 0x1f && bytes[1] === 0x8b)) return bytes;
    if (typeof DecompressionStream === 'undefined') {
      throw new Error(
        'This browser cannot decompress .gz files (no DecompressionStream). ' +
          'Use a current Chrome, Edge, Firefox or Safari.'
      );
    }
    const stream = new Blob([bytes]).stream().pipeThrough(new DecompressionStream('gzip'));
    return new Uint8Array(await new Response(stream).arrayBuffer());
  };

  /**
   * Parses a CCP4/MRC map.  Returns
   *   {size: [nx, ny, nz], start, sampling, cell, data (Float32Array, x
   *    fastest), min, max, mean, rms, label}
   * whatever the axis order in the file (MAPC/MAPR/MAPS).
   */
  J.parseCcp4 = function (bytes) {
    if (bytes.length < 1024) throw new Error('Not a CCP4 map: file shorter than its header.');
    const view = new DataView(bytes.buffer, bytes.byteOffset, bytes.byteLength);
    // machine stamp (word 54): 0x44 little-endian, 0x11 big-endian
    let little = true;
    const stamp = view.getUint8(212);
    if (stamp === 0x11) little = false;
    else if (stamp !== 0x44) {
      const mode = view.getInt32(12, true);
      little = mode >= 0 && mode < 20;
    }
    const i32 = (word) => view.getInt32(4 * (word - 1), little);
    const f32 = (word) => view.getFloat32(4 * (word - 1), little);

    const n = [i32(1), i32(2), i32(3)];
    const mode = i32(4);
    const nstart = [i32(5), i32(6), i32(7)];
    const sampling = [i32(8), i32(9), i32(10)];
    const cell = [f32(11), f32(12), f32(13), f32(14), f32(15), f32(16)];
    let axes = [i32(17), i32(18), i32(19)];
    const nsymbt = Math.max(0, i32(24));
    if (axes.slice().sort().join() !== '1,2,3') axes = [1, 2, 3];
    if (n.some((x) => !(x > 0)) || n[0] * n[1] * n[2] > 64e6) {
      throw new Error(`Not a CCP4 map: grid ${n.join(' x ')}.`);
    }
    const width = { 0: 1, 1: 2, 2: 4 }[mode];
    if (!width) throw new Error(`CCP4 map mode ${mode} is not supported (0, 1 or 2).`);
    const offset = 1024 + nsymbt;
    const count = n[0] * n[1] * n[2];
    if (offset + count * width > bytes.length) throw new Error('CCP4 map is truncated.');
    const read =
      mode === 2
        ? (k) => view.getFloat32(offset + 4 * k, little)
        : mode === 1
          ? (k) => view.getInt16(offset + 2 * k, little)
          : (k) => view.getInt8(offset + k);

    // size and start per crystal axis (x, y, z)
    const size = [0, 0, 0];
    const start = [0, 0, 0];
    for (let k = 0; k < 3; ++k) {
      size[axes[k] - 1] = n[k];
      start[axes[k] - 1] = nstart[k];
    }
    for (let a = 0; a < 3; ++a) if (!(sampling[a] > 0)) sampling[a] = size[a];

    const data = new Float32Array(count);
    const pos = [0, 0, 0];
    const ac = axes[0] - 1, ar = axes[1] - 1, as = axes[2] - 1;
    let k = 0;
    for (let s = 0; s < n[2]; ++s) {
      pos[as] = s;
      for (let r = 0; r < n[1]; ++r) {
        pos[ar] = r;
        for (let c = 0; c < n[0]; ++c, ++k) {
          pos[ac] = c;
          data[pos[0] + size[0] * (pos[1] + size[1] * pos[2])] = read(k);
        }
      }
    }

    let label = '';
    const nlabl = Math.min(10, Math.max(0, i32(56)));
    if (nlabl > 0) {
      const raw = bytes.subarray(224, 224 + 80);
      label = String.fromCharCode.apply(null, Array.from(raw)).replace(/\0/g, '').trim();
    }
    const map = { size, start, sampling, cell, data, label };
    Object.assign(map, J.mapStatistics(data));
    return map;
  };

  /** min, max, mean and rms (deviation from the mean). */
  J.mapStatistics = function (data) {
    let min = Infinity, max = -Infinity, sum = 0, sum2 = 0;
    for (let i = 0; i < data.length; ++i) {
      const v = data[i];
      if (v < min) min = v;
      if (v > max) max = v;
      sum += v;
      sum2 += v * v;
    }
    const mean = sum / data.length;
    const rms = Math.sqrt(Math.max(0, sum2 / data.length - mean * mean));
    return { min, max, mean, rms };
  };

  function wrapIndex(i, n) {
    return ((i % n) + n) % n;
  }

  /** Map value at fractional (u, v, w), trilinear, periodic. */
  J.mapSample = function (map, u, v, w) {
    const [nx, ny, nz] = map.size;
    const x = u * map.sampling[0] - map.start[0];
    const y = v * map.sampling[1] - map.start[1];
    const z = w * map.sampling[2] - map.start[2];
    const x0 = Math.floor(x), y0 = Math.floor(y), z0 = Math.floor(z);
    const fx = x - x0, fy = y - y0, fz = z - z0;
    const d = map.data;
    let value = 0;
    for (let dz = 0; dz < 2; ++dz) {
      const iz = wrapIndex(z0 + dz, nz);
      const wz = dz ? fz : 1 - fz;
      for (let dy = 0; dy < 2; ++dy) {
        const iy = wrapIndex(y0 + dy, ny);
        const wy = dy ? fy : 1 - fy;
        for (let dx = 0; dx < 2; ++dx) {
          const ix = wrapIndex(x0 + dx, nx);
          const wx = dx ? fx : 1 - fx;
          value += wx * wy * wz * d[ix + nx * (iy + ny * iz)];
        }
      }
    }
    return value;
  };

  /**
   * The map in the space-group frame.  Symmetry recovery moves a P1
   * solution by x_sg = sign * x_p1 + shift, so the new map at x_sg is the
   * old one at sign * (x_sg - shift).
   */
  J.transformMap = function (map, sign, shift) {
    const [nx, ny, nz] = map.size;
    const data = new Float32Array(map.data.length);
    let k = 0;
    for (let iz = 0; iz < nz; ++iz) {
      const w = sign * ((iz + map.start[2]) / map.sampling[2] - shift[2]);
      for (let iy = 0; iy < ny; ++iy) {
        const v = sign * ((iy + map.start[1]) / map.sampling[1] - shift[1]);
        for (let ix = 0; ix < nx; ++ix, ++k) {
          const u = sign * ((ix + map.start[0]) / map.sampling[0] - shift[0]);
          data[k] = J.mapSample(map, u, v, w);
        }
      }
    }
    const out = Object.assign({}, map, { data });
    Object.assign(out, J.mapStatistics(data));
    return out;
  };

  /* ------------------------------------------------------------------ */
  /* Cell geometry and symmetry operations                              */
  /* ------------------------------------------------------------------ */

  /** Orthogonalization matrix (rows), a along x, b in the xy plane. */
  J.orthogonalization = function (cell) {
    const [a, b, c] = cell;
    const rad = Math.PI / 180;
    const ca = Math.cos(cell[3] * rad), cb = Math.cos(cell[4] * rad);
    const cg = Math.cos(cell[5] * rad), sg = Math.sin(cell[5] * rad);
    const volume =
      a * b * c * Math.sqrt(Math.max(0, 1 - ca * ca - cb * cb - cg * cg + 2 * ca * cb * cg));
    return [
      [a, b * cg, c * cb],
      [0, b * sg, (c * (ca - cb * cg)) / sg],
      [0, 0, volume / (a * b * sg)],
    ];
  };

  J.toCartesian = function (m, f) {
    return [
      m[0][0] * f[0] + m[0][1] * f[1] + m[0][2] * f[2],
      m[1][0] * f[0] + m[1][1] * f[1] + m[1][2] * f[2],
      m[2][0] * f[0] + m[2][1] * f[1] + m[2][2] * f[2],
    ];
  };

  /** Shortest distance (A) between fractional points over lattice translations. */
  J.periodicDistance = function (m, f1, f2) {
    const d = [0, 1, 2].map((a) => {
      const x = f2[a] - f1[a];
      return x - Math.round(x);
    });
    let best = Infinity;
    for (let i = -1; i <= 1; ++i)
      for (let j = -1; j <= 1; ++j)
        for (let k = -1; k <= 1; ++k) {
          const c = J.toCartesian(m, [d[0] + i, d[1] + j, d[2] + k]);
          best = Math.min(best, Math.hypot(c[0], c[1], c[2]));
        }
    return best;
  };

  function parseNumber(text) {
    const parts = text.split('/');
    const value = parts.length === 2 ? Number(parts[0]) / Number(parts[1]) : Number(text);
    if (!Number.isFinite(value)) throw new Error(`Bad number "${text}" in symmetry operation.`);
    return value;
  }

  /** "-x,y+1/2,-z+1/2" -> {R (rows), t}: x' = R x + t. */
  J.parseSymop = function (text) {
    const parts = String(text).toLowerCase().replace(/\s+/g, '').split(',');
    if (parts.length !== 3) throw new Error(`Bad symmetry operation "${text}".`);
    const R = [[0, 0, 0], [0, 0, 0], [0, 0, 0]];
    const t = [0, 0, 0];
    parts.forEach((part, row) => {
      const term = /([+-]?)([^+-]+)/g;
      let m, used = 0;
      while ((m = term.exec(part)) !== null) {
        used += m[0].length;
        const sign = m[1] === '-' ? -1 : 1;
        const letter = m[2].match(/[xyz]/);
        if (letter) {
          const coefficient = m[2].replace(letter[0], '').replace('*', '');
          R[row]['xyz'.indexOf(letter[0])] += sign * (coefficient === '' ? 1 : parseNumber(coefficient));
        } else {
          t[row] += sign * parseNumber(m[2]);
        }
      }
      if (used !== part.length || part === '') {
        throw new Error(`Bad symmetry operation "${text}".`);
      }
    });
    return { R, t };
  };

  J.applySymop = function (op, f) {
    return [0, 1, 2].map(
      (r) => op.R[r][0] * f[0] + op.R[r][1] * f[1] + op.R[r][2] * f[2] + op.t[r]
    );
  };

  /* ------------------------------------------------------------------ */
  /* Elements                                                           */
  /* ------------------------------------------------------------------ */

  // covalent radii (A) and CPK-like colours; unknown elements fall back to
  // carbon-sized grey
  const ELEMENTS = {
    H: [0.31, '#f2f2f2'], He: [0.28, '#d9ffff'], Li: [1.28, '#cc80ff'], Be: [0.96, '#c2ff00'],
    B: [0.84, '#ffb5b5'], C: [0.76, '#7b7b7b'], N: [0.71, '#3050f8'], O: [0.66, '#ff0d0d'],
    F: [0.57, '#90e050'], Na: [1.66, '#ab5cf2'], Mg: [1.41, '#8aff00'], Al: [1.21, '#bfa6a6'],
    Si: [1.11, '#f0c8a0'], P: [1.07, '#ff8000'], S: [1.05, '#e6c619'], Cl: [1.02, '#1ff01f'],
    K: [2.03, '#8f40d4'], Ca: [1.76, '#3dff00'], Ti: [1.6, '#bfc2c7'], V: [1.53, '#a6a6ab'],
    Cr: [1.39, '#8a99c7'], Mn: [1.39, '#9c7ac7'], Fe: [1.32, '#e06633'], Co: [1.26, '#f090a0'],
    Ni: [1.24, '#50d050'], Cu: [1.32, '#c88033'], Zn: [1.22, '#7d80b0'], Ga: [1.22, '#c28f8f'],
    Ge: [1.2, '#668f8f'], As: [1.19, '#bd80e3'], Se: [1.2, '#ffa100'], Br: [1.2, '#a62929'],
    Rb: [2.2, '#702eb0'], Sr: [1.95, '#00ff00'], Zr: [1.75, '#94e0e0'], Mo: [1.54, '#54b5b5'],
    Ru: [1.46, '#248f8f'], Rh: [1.42, '#0a7d8c'], Pd: [1.39, '#006985'], Ag: [1.45, '#c0c0c0'],
    Cd: [1.44, '#ffd98f'], Sn: [1.39, '#668080'], Sb: [1.39, '#9e63b5'], Te: [1.38, '#d47a00'],
    I: [1.39, '#940094'], Cs: [2.44, '#57178f'], Ba: [2.15, '#00c900'], W: [1.62, '#2194d6'],
    Re: [1.51, '#267dab'], Os: [1.44, '#266696'], Ir: [1.41, '#175487'], Pt: [1.36, '#d0d0e0'],
    Au: [1.36, '#ffd123'], Hg: [1.32, '#b8b8d0'], Pb: [1.46, '#575961'], Bi: [1.48, '#9e4fb5'],
    U: [1.96, '#008fff'],
  };

  J.element = function (symbol) {
    const key = symbol ? symbol[0].toUpperCase() + symbol.slice(1).toLowerCase() : '';
    const e = ELEMENTS[key];
    return e ? { symbol: key, radius: e[0], color: e[1] } : null;
  };

  /* ------------------------------------------------------------------ */
  /* Methods and their tabs                                             */
  /* ------------------------------------------------------------------ */

  // Tabs shared by several methods.  `match` lists step-name patterns.
  const TAB = {
    data: {
      id: 'data', label: 'Normalization',
      match: [/^strong_reflections$/, /^e_?values?$/, /^normali[sz]/, /^wilson/],
    },
    patterson: { id: 'patterson', label: 'Patterson', match: [/^patterson/] },
    superposition: {
      id: 'superposition', label: 'Superposition',
      match: [/^superposition/, /^single_image/],
    },
    symmetry: { id: 'symmetry', label: 'Symmetry', match: [/^symmetry/, /^space_group/, /^origin/] },
    density: { id: 'density', label: 'Density modification', match: [/^density_cycle/, /^density/] },
    atoms: { id: 'atoms', label: 'Atoms', match: [/^asu_peaks$/, /^atoms$/, /^peaks?$/, /^assign/] },
    refinement: { id: 'refinement', label: 'Refinement', match: [/^refine/] },
    structure: { id: 'structure', label: 'Structure', match: [/^structure/, /^build/] },
  };

  /**
   * Each method: label, step-name patterns that identify it when the
   * manifest has no "method", and its tabs in the order of the procedure.
   * A tab listed here but with no steps in a run is shown disabled ("not
   * recorded") so that the shape of the method stays visible.
   */
  J.METHODS = {
    direct: {
      label: 'Direct methods',
      summary:
        'Phases of the strongest normalized reflections from Sigma-2 triplets ' +
        'and the tangent formula, started from Patterson superposition images ' +
        'and from random phases; the best start is moved into the space group ' +
        'and improved by density modification.',
      detect: [/^emap_/, /^tangent/],
      tabs: [
        TAB.data, TAB.patterson, TAB.superposition,
        { id: 'phasing', label: 'Tangent formula', match: [/^emap_/, /^tangent/, /^triplets?/] },
        { id: 'freelunch', label: 'Free lunch', match: [/^dual_space_free_lunch/, /^free_lunch_/] },
        TAB.symmetry, TAB.density, TAB.atoms, TAB.refinement, TAB.structure,
      ],
    },
    intrinsic_phasing: {
      label: 'Intrinsic phasing',
      summary:
        'The same starting phases as direct methods (Patterson superposition ' +
        'or random), refined by dual-space recycling instead of the tangent ' +
        'formula: structure factors Gc of the current density give new ' +
        'coefficients m G0 - (m-1) Gc, and each cycle the density is ' +
        'multiplied by a mask of Gaussians on its peaks, with some peaks ' +
        'deleted at random every few cycles. The best start (highest CC) is ' +
        'moved into the space group ' +
        'and improved by density modification.',
      // dual_space_free_lunch_* steps belong to direct methods
      detect: [/^dual_space_(?!free_lunch)/, /^intrinsic/, /^trial_/],
      tabs: [
        TAB.data, TAB.patterson, TAB.superposition,
        {
          id: 'dualspace', label: 'Dual-space recycling',
          match: [/^dual_space_(?!free_lunch)/, /^intrinsic/, /^trial_/, /^recycl/, /^cycle_/, /^emap_/],
        },
        { id: 'freelunch', label: 'Free lunch', match: [/^free_lunch_/] },
        TAB.symmetry, TAB.density, TAB.atoms, TAB.refinement, TAB.structure,
      ],
    },
    charge_flipping: {
      label: 'Charge flipping',
      summary:
        'The same starting phases as direct methods (Patterson superposition ' +
        'or random), then charge flipping on every reflection: the density ' +
        'below a threshold delta has its sign flipped and is transformed ' +
        'back, keeping the observed amplitudes, until the R value drops ' +
        '(convergence). With the AAR variant the old low density is added ' +
        'back to each new density. The best trial (lowest R) is moved into the space ' +
        'group and improved by density modification.',
      detect: [/flip/, /^cf_/],
      tabs: [
        TAB.data, TAB.patterson, TAB.superposition,
        {
          id: 'flipping', label: 'Charge flipping',
          match: [/^charge_flip/, /^flip/, /^cf_/, /^cycle_/, /^emap_/],
        },
        TAB.symmetry, TAB.density, TAB.atoms, TAB.refinement, TAB.structure,
      ],
    },
    patterson: {
      label: 'Patterson method',
      summary:
        'Heavy atoms located from the Patterson map (vectors and superposition), ' +
        'then the light atoms from Fourier recycling.',
      detect: [/^heavy/, /^fourier/],
      tabs: [
        TAB.data, TAB.patterson, TAB.superposition,
        { id: 'heavy', label: 'Heavy atoms', match: [/^heavy/] },
        { id: 'fourier', label: 'Fourier recycling', match: [/^fourier/, /^recycl/, /^emap_/] },
        TAB.symmetry, TAB.atoms, TAB.structure,
      ],
    },
  };

  const ALIASES = {
    direct: 'direct', direct_methods: 'direct', dm: 'direct', tangent: 'direct',
    intrinsic_phasing: 'intrinsic_phasing', intrinsic: 'intrinsic_phasing',
    dual_space: 'intrinsic_phasing', shelxt: 'intrinsic_phasing',
    charge_flipping: 'charge_flipping', charge_flip: 'charge_flipping',
    flipping: 'charge_flipping', cf: 'charge_flipping', superflip: 'charge_flipping',
    patterson: 'patterson', patterson_method: 'patterson', heavy_atom: 'patterson',
    heavy_atom_method: 'patterson',
  };

  function methodKey(text) {
    return String(text).trim().toLowerCase().replace(/[\s-]+/g, '_');
  }

  /**
   * Which method produced the steps: the manifest's "method" when given,
   * otherwise inferred from the step names.  Returns {key, label, source,
   * raw}; key "generic" when unknown.
   */
  J.detectMethod = function (manifest) {
    const raw = manifest && manifest.method;
    if (typeof raw === 'string' && raw.trim() !== '') {
      const key = ALIASES[methodKey(raw)];
      if (key) return { key, label: J.METHODS[key].label, source: 'manifest', raw };
      return { key: 'generic', label: `Unknown method "${raw}"`, source: 'manifest', raw };
    }
    const names = ((manifest && manifest.steps) || []).map((s) => String(s.name));
    // most specific first: intrinsic-phasing runs also have emap_* steps
    for (const key of ['intrinsic_phasing', 'charge_flipping', 'patterson', 'direct']) {
      if (names.some((n) => J.METHODS[key].detect.some((re) => re.test(n)))) {
        return { key, label: J.METHODS[key].label, source: 'steps', raw: null };
      }
    }
    return { key: 'generic', label: 'Unknown method', source: 'none', raw: null };
  };

  /** Tabs of a generic run: every known tab, in the first order seen. */
  function genericTabs() {
    const seen = new Map();
    for (const m of Object.values(J.METHODS)) {
      for (const tab of m.tabs) if (!seen.has(tab.id)) seen.set(tab.id, tab);
    }
    return Array.from(seen.values());
  }

  /**
   * Groups the steps into the method's tabs.  Returns [{id, label, steps,
   * expected}], with "overview" first and "other" (unmatched steps) last.
   * Tabs of the method with no steps are kept with an empty list; for an
   * unknown method only the tabs that have steps are kept.
   */
  J.groupSteps = function (methodKey_, steps) {
    const known = J.METHODS[methodKey_];
    const tabs = (known ? known.tabs : genericTabs()).map((t) => ({
      id: t.id, label: t.label, match: t.match, steps: [], expected: Boolean(known),
    }));
    const other = { id: 'other', label: 'Other steps', match: [], steps: [], expected: false };
    for (const step of steps) {
      const name = String(step.name);
      const tab = tabs.find((t) => t.match.some((re) => re.test(name)));
      (tab || other).steps.push(step);
    }
    const result = [{ id: 'overview', label: 'Overview', steps: [], expected: true }];
    for (const t of tabs) if (t.steps.length > 0 || t.expected) result.push(t);
    if (other.steps.length > 0) result.push(other);
    return result;
  };

  /* ------------------------------------------------------------------ */
  /* Frames: which coordinates a step's map and peaks are in            */
  /* ------------------------------------------------------------------ */

  J.FRAME_NOTES = {
    'Patterson (interatomic vectors)':
      'Patterson space: each peak is a vector between two atoms, not an atom. ' +
      'The origin peak is every atom with itself.',
    'P1 image (origin at an atom)':
      'Superposition image in P1: the origin sits on one atom of the structure ' +
      '(the start of the shift vector), so positions are atoms relative to it.',
    'P1 solution':
      'Phased map in P1, at the arbitrary origin and hand the phases came out ' +
      'with. The symmetry step finds the move into the space group: ' +
      'x\' = s x + t (s = -1 if the hand is inverted).',
    'space group':
      'Space-group frame: the conventional origin of the space group in the input file.',
    'space group (standard origin)':
      'Space-group frame at the standard origin: of the origins International Tables permits for this ' +
      'space group (and the symmetry images of the structure), the one that puts the centre of mass of the ' +
      'main molecule nearest the cell centre, with ions and solvent next to it (the density is moved with ' +
      'it). Every solution of a structure is placed alike.',
  };

  /** Space-group frames: as given, or at the standard origin. */
  J.isSpaceGroupFrame = (frame) => frame === 'space group' || frame === 'space group (standard origin)';

  /** Origin shift and hand from the symmetry step, if there is one. */
  J.frameTransform = function (steps) {
    for (const s of steps) {
      const e = s.extra || {};
      if (Array.isArray(e.origin_shift) && e.origin_shift.length === 3) {
        return { shift: e.origin_shift.map(Number), sign: e.inverted ? -1 : 1, step: s.step };
      }
    }
    return null;
  };

  /**
   * Which map a step is drawn on: its own, or for a step without a map the
   * latest earlier map in the same frame (or a P1-solution map moved into
   * the space-group frame).  Returns {step, transform} or null.
   */
  J.backgroundMap = function (steps, index, transform) {
    const step = steps[index];
    if (step.map) return { step, transform: null };
    if (!step.peaks || !step.frame) return null;
    if (step.frame === 'space group (standard origin)') {
      // the density moved by the change of origin (the rest of the change is
      // a symmetry operation, which leaves the density as it is)
      const oc = (step.extra || {}).origin_change;
      if (!oc || !Array.isArray(oc.shift)) return null;
      for (let i = index - 1; i >= 0; --i) {
        const s = steps[i];
        if (!s.map) continue;
        if (s.frame === 'space group') {
          return { step: s, transform: { sign: oc.sign, shift: oc.shift.map(Number) } };
        }
        if (s.frame === 'P1 solution' && transform) {
          // P1 -> space group (x' = s1 x + t1), then x'' = s2 x' + t2
          return {
            step: s,
            transform: {
              sign: oc.sign * transform.sign,
              shift: transform.shift.map((t, a) => oc.sign * t + Number(oc.shift[a])),
            },
          };
        }
      }
      return null;
    }
    for (let i = index - 1; i >= 0; --i) {
      const s = steps[i];
      if (!s.map) continue;
      if (s.frame === step.frame) return { step: s, transform: null };
      if (step.frame === 'space group' && s.frame === 'P1 solution' && transform) {
        return { step: s, transform };
      }
    }
    return null;
  };

  /** Basic checks on a parsed steps.json; returns a list of problems. */
  J.validateManifest = function (m) {
    const problems = [];
    if (!m || typeof m !== 'object') return ['steps.json is not a JSON object.'];
    if (m.format !== 'jardin-steps') problems.push(`format is "${m.format}", expected "jardin-steps".`);
    if (!Array.isArray(m.steps)) problems.push('no "steps" list.');
    if (!Array.isArray(m.cell) || m.cell.length !== 6) problems.push('no unit cell.');
    if (m.version > 1) problems.push(`version ${m.version} is newer than this viewer (1); some parts may not show.`);
    return problems;
  };
})(typeof window !== 'undefined' ? window : globalThis);
