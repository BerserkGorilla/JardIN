/*
 * JardIN educational viewer - the page: loading, method tabs, step pages.
 */
(function () {
  'use strict';

  const J = window.JardIN;
  const $ = (selector, root) => (root || document).querySelector(selector);

  /** Small element builder: h('div', {class: 'x', onclick: f}, children...). */
  function h(tag, attrs, ...children) {
    const el = document.createElement(tag);
    for (const [key, value] of Object.entries(attrs || {})) {
      if (value === null || value === undefined || value === false) continue;
      if (key === 'class') el.className = value;
      else if (key === 'text') el.textContent = value;
      else if (key === 'html') el.innerHTML = value;
      else if (key.startsWith('on')) el.addEventListener(key.slice(2), value);
      else if (value === true) el.setAttribute(key, '');
      else el.setAttribute(key, value);
    }
    for (const child of children.flat(Infinity)) {
      if (child === null || child === undefined || child === false) continue;
      el.appendChild(typeof child === 'string' || typeof child === 'number' ? document.createTextNode(String(child)) : child);
    }
    return el;
  }

  const fmt = (v, d) => J.formatNumber(v, d);
  const everyCycles = (n) => (Number(n) === 1 ? 'every cycle' : Number(n) > 1 ? `every ${n} cycles` : 'never');

  /** replaceChildren without the null/false placeholders (which it would print). */
  function fill(el, ...children) {
    el.replaceChildren(...children.flat(Infinity).filter((c) => c !== null && c !== undefined && c !== false && c !== ''));
  }

  /* ------------------------------------------------------------------ */
  /* Tooltip                                                            */
  /* ------------------------------------------------------------------ */

  const tooltip = {
    el: null,
    show(html, x, y) {
      const el = this.el;
      el.innerHTML = html;
      el.hidden = false;
      const box = el.getBoundingClientRect();
      let left = x + 14, top = y + 14;
      if (left + box.width > window.innerWidth - 8) left = x - box.width - 14;
      if (top + box.height > window.innerHeight - 8) top = y - box.height - 14;
      el.style.left = `${Math.max(4, left)}px`;
      el.style.top = `${Math.max(4, top)}px`;
    },
    hide() {
      if (this.el) this.el.hidden = true;
    },
  };

  /* ------------------------------------------------------------------ */
  /* State                                                              */
  /* ------------------------------------------------------------------ */

  const view = {
    plane: 'z',
    index: 0,
    indexLocked: false,
    colormap: 'auto',
    clip: 8,
    contours: true,
    contourSigma: 3,
    smooth: true,
    labels: true,
    thickness: 1.0,
    threshold: 3,
    showMap: true,
    labels3d: false,
    copies: false,
    spaceGroupFrame: false,
  };

  let state = null; // the loaded run
  let renderToken = 0;
  let current = null; // what the viewers of the open step show

  // what each kind of tab is about (shown on the tab and when empty)
  const TAB_ABOUT = {
    overview: 'The run at a glance: the method, the data and the main results.',
    data: 'Normalized structure factors E: the intensities corrected for the fall-off with resolution, and the strong reflections used for phasing.',
    patterson: 'The Patterson map, computed from the intensities alone: its peaks are vectors between atoms.',
    superposition: 'Patterson superposition: the map is shifted by a strong vector and overlapped with itself, leaving images of the structure.',
    phasing: 'Phases of the strong reflections from the tangent formula, from different starting sets; each start gives an E-map.',
    freelunch: 'Free lunch: reflections beyond the resolution of the data take the amplitudes and phases of the current model and are added to every density, which sharpens the peaks. In intrinsic phasing it runs inside the recycling (on by default); in direct methods it is an optional stage on the best solution before the density modification.',
    dualspace: 'Dual-space recycling: structure factors of the density give new coefficients m G0 - (m-1) Gc, and a mask of Gaussians on the density peaks sharpens the density every cycle; every few cycles some peaks are deleted from it at random.',
    flipping: 'Charge flipping: density below a small threshold changes sign each cycle while the observed amplitudes are kept.',
    heavy: 'Heavy-atom positions from the Patterson vectors.',
    fourier: 'Fourier recycling: phases from the atoms found so far reveal more atoms.',
    symmetry: 'Space-group symmetry recovered from the P1 phases: the origin shift and hand that make the phases obey the symmetry.',
    density: 'Density modification: phases averaged over symmetry-equivalent reflections, negative density set to zero, and back again.',
    atoms: 'Peaks of the final density and their identification as atoms.',
    refinement: 'Least-squares refinement of the atoms (positions and isotropic displacement parameters) with a check of the model each round: an atom much sharper than its bonded neighbours gets a heavier element, a much more diffuse one a lighter element; atoms at impossible distances are killed; peaks of the difference map above 1 electron become new atoms - each change only if the fit improves.',
    structure: 'Structure building: the atoms moved to the symmetry images that make connected molecules.',
    other: 'Steps this viewer has no tab for.',
  };

  /* ------------------------------------------------------------------ */
  /* Loading                                                            */
  /* ------------------------------------------------------------------ */

  function setStatus(text, isError) {
    const el = $('#status');
    el.textContent = text || '';
    el.classList.toggle('error', Boolean(isError));
    el.hidden = !text;
  }

  async function load(source) {
    setStatus('Reading steps.json ...');
    let manifest;
    try {
      manifest = JSON.parse(await source.text('steps.json'));
    } catch (error) {
      throw new Error(`steps.json could not be read: ${error.message}`);
    }
    const problems = J.validateManifest(manifest);
    if (!Array.isArray(manifest.steps) || !Array.isArray(manifest.cell)) {
      throw new Error(`This is not a JardIN steps file: ${problems.join(' ')}`);
    }
    const steps = manifest.steps.slice().sort((a, b) => a.step - b.step);
    const method = J.detectMethod(manifest);
    const symops = [];
    for (const text of manifest.symmetry_operations || []) {
      try {
        symops.push({ text, op: J.parseSymop(text) });
      } catch (error) {
        problems.push(error.message);
      }
    }
    state = {
      source,
      manifest,
      steps,
      method,
      tabs: J.groupSteps(method.key, steps),
      transform: J.frameTransform(steps),
      symops,
      problems,
      maps: new Map(),
      tab: 'overview',
      index: -1,
    };
    view.indexLocked = false;
    const name = (manifest.source || source.label || '').split(/[\\/]/).pop();
    document.title = `JardIN steps - ${name}`;
    $('#welcome').hidden = true;
    $('#workspace').hidden = false;
    $('#timeline').hidden = false;
    renderHeader();
    renderTabs();
    setStatus(problems.length ? `Note: ${problems.join(' ')}` : '');
    const fromHash = Number((location.hash.match(/step=(\d+)/) || [])[1]);
    const index = steps.findIndex((s) => s.step === fromHash);
    if (index >= 0) selectStep(index);
    else selectTab('overview');
  }

  async function loadSafely(makeSource) {
    try {
      await load(makeSource());
    } catch (error) {
      console.error(error);
      setStatus(error.message, true);
    }
  }

  /** A step's own map (decompressed and parsed once). */
  function stepMap(index) {
    const key = `map:${index}`;
    if (!state.maps.has(key)) {
      const step = state.steps[index];
      const promise = (async () => {
        const raw = await state.source.bytes(step.map);
        const map = J.parseCcp4(await J.gunzip(raw));
        if (typeof step.rms === 'number' && step.rms > 0) map.rms = step.rms;
        return map;
      })();
      promise.catch(() => state && state.maps.delete(key));
      state.maps.set(key, promise);
    }
    return state.maps.get(key);
  }

  /** A map moved into another frame (by default the P1 solution into the
      space-group frame). */
  function spaceGroupMap(index, transform) {
    const t = transform || state.transform;
    const key = `sg:${index}:${t.sign}:${t.shift.join(',')}`;
    if (!state.maps.has(key)) {
      state.maps.set(key, stepMap(index).then((map) => {
        const moved = J.transformMap(map, t.sign, t.shift);
        moved.rms = map.rms;
        return moved;
      }));
    }
    return state.maps.get(key);
  }

  /* ------------------------------------------------------------------ */
  /* Header, tabs, step list, timeline                                  */
  /* ------------------------------------------------------------------ */

  function renderHeader() {
    const m = state.method;
    const how =
      m.source === 'manifest'
        ? `from steps.json (method "${m.raw}")`
        : m.source === 'steps'
          ? 'inferred from the step names'
          : 'not recorded and not recognised';
    $('#method').replaceChildren(
      h('span', { class: 'method-label', text: m.label }),
      h('span', { class: 'method-how', text: how })
    );
    $('#method').hidden = false;
  }

  function tabOf(index) {
    const step = state.steps[index];
    return state.tabs.find((t) => t.steps.includes(step));
  }

  function renderTabs() {
    const nav = $('#tabs');
    nav.replaceChildren(
      ...state.tabs.map((tab) => {
        const empty = tab.id !== 'overview' && tab.steps.length === 0;
        return h(
          'button',
          {
            class: `tab${tab.id === state.tab ? ' active' : ''}${empty ? ' empty' : ''}`,
            role: 'tab',
            'aria-selected': String(tab.id === state.tab),
            title: (TAB_ABOUT[tab.id] || '') + (empty ? ' (not recorded in this run)' : ''),
            onclick: () => selectTab(tab.id),
          },
          tab.label,
          tab.id !== 'overview' ? h('span', { class: 'count', text: String(tab.steps.length) }) : null
        );
      })
    );
  }

  function renderStepList(tab) {
    const aside = $('#steplist');
    if (tab.id === 'overview' || tab.steps.length === 0) {
      aside.hidden = true;
      return;
    }
    aside.hidden = false;
    aside.replaceChildren(
      h('h3', { text: tab.label }),
      h('p', { class: 'muted small', text: TAB_ABOUT[tab.id] || '' }),
      h(
        'ol',
        { class: 'steps' },
        tab.steps.map((step) => {
          const index = state.steps.indexOf(step);
          return h(
            'li',
            {},
            h(
              'button',
              {
                class: index === state.index ? 'active' : '',
                onclick: () => selectStep(index),
                title: step.name,
              },
              h('span', { class: 'num', text: String(step.step) }),
              h('span', { class: 'step-title', text: step.title }),
              step.map ? h('span', { class: 'has-map', title: 'has a map', text: 'map' }) : null
            )
          );
        })
      )
    );
  }

  function renderTimeline() {
    const n = state.steps.length;
    const i = state.index;
    $('#prev').disabled = i <= 0;
    $('#next').disabled = i >= n - 1;
    $('#position').textContent = i < 0 ? `${n} steps` : `Step ${state.steps[i].step} of ${n}`;
    $('#chips').replaceChildren(
      ...state.steps.map((step, k) =>
        h('button', {
          class: `chip${k === i ? ' active' : ''}${step.map ? ' map' : ''}`,
          title: `${step.step}. ${step.title} (${(tabOf(k) || {}).label || ''})`,
          'aria-label': `Step ${step.step}: ${step.title}`,
          onclick: () => selectStep(k),
          text: String(step.step),
        })
      )
    );
  }

  function selectTab(id) {
    const tab = state.tabs.find((t) => t.id === id) || state.tabs[0];
    state.tab = tab.id;
    if (tab.steps.length > 0) {
      selectStep(state.steps.indexOf(tab.steps[0]));
      return;
    }
    state.index = -1;
    history.replaceState(null, '', location.pathname + location.search);
    renderTabs();
    renderStepList(tab);
    renderTimeline();
    if (tab.id === 'overview') renderOverview();
    else renderEmptyTab(tab);
  }

  function selectStep(index) {
    if (index < 0 || index >= state.steps.length) return;
    state.index = index;
    const tab = tabOf(index);
    state.tab = tab ? tab.id : 'other';
    history.replaceState(null, '', `${location.pathname}${location.search}#step=${state.steps[index].step}`);
    renderTabs();
    renderStepList(tab);
    renderTimeline();
    renderStep(index);
  }

  /* ------------------------------------------------------------------ */
  /* Shared pieces                                                      */
  /* ------------------------------------------------------------------ */

  function tiles(items) {
    return h(
      'div',
      { class: 'tiles' },
      items
        .filter((t) => t.value !== undefined && t.value !== null)
        .map((t) =>
          h('div', { class: 'tile', title: t.note || '' }, h('span', { class: 'tile-label', text: t.label }), h('span', { class: 'tile-value', text: String(t.value) }), t.sub ? h('span', { class: 'tile-sub', text: t.sub }) : null)
        )
    );
  }

  function panel(title, ...children) {
    return h('section', { class: 'panel' }, h('h3', { text: title }), children);
  }

  function frameChip(frame) {
    return frame ? h('span', { class: 'chip-frame', title: J.FRAME_NOTES[frame] || '', text: frame }) : null;
  }

  function vector(v, d) {
    return Array.isArray(v) ? v.map((x) => fmt(Number(x), d === undefined ? 3 : d)).join(', ') : String(v);
  }

  /** The recorded values of a step, generically. */
  function rawValues(step, open) {
    const extra = step.extra || {};
    const rows = Object.entries(extra).map(([key, value]) =>
      h(
        'tr',
        {},
        h('th', { text: key }),
        h('td', {
          text:
            typeof value === 'number'
              ? fmt(value)
              : typeof value === 'object'
                ? JSON.stringify(value)
                : String(value),
        })
      )
    );
    if (step.map) {
      rows.push(h('tr', {}, h('th', { text: 'map' }), h('td', { text: `${step.map} (${(step.grid || []).join(' x ')} grid)` })));
      for (const k of ['minimum', 'maximum', 'rms']) {
        if (k in step) rows.push(h('tr', {}, h('th', { text: k }), h('td', { text: fmt(step[k]) })));
      }
    }
    if (rows.length === 0) return null;
    return h(
      'details',
      { class: 'panel raw', open: open || null },
      h('summary', { text: 'Recorded values' }),
      h('table', { class: 'kv' }, h('tbody', {}, rows))
    );
  }

  /* ------------------------------------------------------------------ */
  /* Peaks                                                              */
  /* ------------------------------------------------------------------ */

  function valueName(step) {
    if (J.isSpaceGroupFrame(step.frame)) return 'integral';
    const peaks = step.peaks || [];
    if (peaks.length && Math.abs(Math.max(...peaks.map((p) => p.value)) - 999) < 1e-6) return 'relative';
    return 'value';
  }

  /** Z estimate of an integrated density, from the atoms step: integral =
      k Z^p (older runs: Z = scale x integral); null when unknown. */
  function atomsScale() {
    const atoms = state.steps.find((s) => s.name === 'atoms');
    const e = atoms && atoms.extra;
    if (!e) return null;
    if (typeof e.k === 'number' && typeof e.exponent === 'number' && e.k > 0) {
      return (value) => (value > 0 ? Math.pow(value / e.k, 1 / e.exponent) : 0);
    }
    return typeof e.scale === 'number' ? (value) => e.scale * value : null;
  }

  /** The peaks of a step as display items (optionally moved to the space-group frame). */
  function displayPeaks(step, toSpaceGroup) {
    const counts = {};
    const name = valueName(step);
    const scale = J.isSpaceGroupFrame(step.frame) ? atomsScale() : null;
    const patterson = step.frame && step.frame.startsWith('Patterson');
    const m = J.orthogonalization(state.manifest.cell);
    const qColor = getComputedStyle(document.documentElement).getPropertyValue('--qpeak').trim() || '#f47230';
    const move = (f) => {
      if (!toSpaceGroup) return f;
      const t = state.transform;
      return f.map((x, a) => {
        const y = t.sign * x + t.shift[a];
        return y - Math.floor(y);
      });
    };
    // dual-space masks: the peaks deleted at random (drawn, not tabulated)
    const deleted = ((step.extra || {}).deleted_peaks || [])
      .filter((d) => Array.isArray(d) && d.length === 3)
      .map((d, i) => ({
        index: i + 1,
        f: move(d.map(Number)),
        raw: { height: null, value: null },
        label: `D${i + 1}`,
        element: null,
        color: '#9c9c9c',
        radius: 0.45,
        detail: 'deleted from this mask at random',
        z: null,
        deleted: true,
      }));
    return (step.peaks || []).map((p, i) => {
      const f = move([p.u, p.v, p.w]);
      const element = p.element ? J.element(p.element) : null;
      let label;
      if (p.element) {
        const sym = element ? element.symbol : p.element;
        counts[sym] = (counts[sym] || 0) + 1;
        label = `${sym}${counts[sym]}`;
      } else {
        label = `Q${i + 1}`;
      }
      let detail = `height ${fmt(p.height)} · ${name} ${fmt(p.value)}`;
      const z = scale !== null ? scale(p.value) : null;
      if (z !== null) detail += ` · Z ≈ ${z.toFixed(1)}`;
      if (patterson) {
        const c = J.toCartesian(m, f.map((x) => x - Math.round(x)));
        detail += ` · vector ${Math.hypot(c[0], c[1], c[2]).toFixed(2)} A`;
      }
      return {
        index: i + 1,
        f,
        raw: p,
        label,
        element: element ? element.symbol : p.element || null,
        color: element ? element.color : qColor,
        radius: element ? element.radius : 0.55,
        detail,
        z,
      };
    }).concat(deleted);
  }

  function peaksTable(step, all) {
    const peaks = all.filter((p) => !p.deleted);
    if (!peaks.length) return null;
    const names = step.frame && step.frame.startsWith('Patterson') ? ['u', 'v', 'w'] : ['x', 'y', 'z'];
    const hasElement = peaks.some((p) => p.element);
    const hasZ = peaks.some((p) => p.z !== null);
    const name = valueName(step);
    const head = h(
      'tr',
      {},
      h('th', { text: '#' }),
      h('th', { text: 'label' }),
      names.map((n) => h('th', { class: 'num', text: n })),
      h('th', { class: 'num', text: 'height' }),
      h('th', { class: 'num', text: name, title: name === 'integral' ? 'density integrated in a 0.7 A sphere' : name === 'relative' ? 'height scaled so that the strongest peak is 999' : '' }),
      hasZ ? h('th', { class: 'num', text: 'Z est.', title: 'atomic number from the assignment scale x integral' }) : null
    );
    const rows = peaks.map((p) =>
      h(
        'tr',
        {
          class: 'clickable',
          title: 'Show the section through this peak',
          onclick: () => {
            const k = { x: 0, y: 1, z: 2 }[view.plane];
            if (current && current.map) {
              const map = current.map;
              view.index = J.wrapGrid(Math.round(p.f[k] * map.sampling[k] - map.start[k]), map.size[k]);
              view.indexLocked = true;
              updateViews();
              $('#viewers').scrollIntoView({ behavior: 'smooth', block: 'nearest' });
            }
          },
        },
        h('td', { class: 'num', text: String(p.index) }),
        h('td', {}, hasElement ? h('span', { class: 'dot', style: `background:${p.color}` }) : null, p.label),
        p.f.map((x) => h('td', { class: 'num', text: x.toFixed(4) })),
        h('td', { class: 'num', text: fmt(p.raw.height) }),
        h('td', { class: 'num', text: fmt(p.raw.value) }),
        hasZ ? h('td', { class: 'num', text: p.z.toFixed(1) }) : null
      )
    );
    return h(
      'details',
      { class: 'panel', open: true },
      h('summary', { text: `Peaks (${peaks.length})` }),
      h('div', { class: 'table-wrap' }, h('table', { class: 'data' }, h('thead', {}, head), h('tbody', {}, rows)))
    );
  }

  J.wrapGrid = (i, n) => ((i % n) + n) % n;

  /* ------------------------------------------------------------------ */
  /* Step-specific panels                                               */
  /* ------------------------------------------------------------------ */

  function panelStrong(step) {
    const e = step.extra || {};
    return panel(
      'Data used for phasing',
      tiles([
        { label: 'Reflections (P1)', value: e.all_reflections },
        { label: `Strong, |E| > ${e.e_min}`, value: e.strong, note: 'reflections with |E| above the threshold' },
        { label: 'Independent strong', value: e.independent, note: 'one of each Friedel pair' },
        { label: 'Sigma-2 triplets', value: e.sigma2_pairs, note: 'phase relations h + k + l = 0 among the strong reflections' },
        { label: 'Starting set', value: e.starting_set, note: 'reflections phased at the start of each trial' },
        { label: 'Atoms in the cell', value: e.atoms_in_cell },
        e.phasing === 'dual space'
          ? { label: 'q (G0 of the recycling)', value: e.q_direct, sub: 'G0 = E^q |F|^(1-q)' }
          : { label: 'q (tangent formula)', value: e.q_direct, sub: 'amplitudes E^q |F|^(1-q)' },
        { label: 'q (atom assignment)', value: e.q_assign },
      ]),
      e.phasing === 'dual space'
        ? h('div', {}, h('h4', { text: 'Dual-space recycling' }), tiles([
            { label: 'Cycles per trial', value: e.cycles },
            { label: 'Coefficients', value: e.m !== undefined ? `${fmt(e.m)} G0 - ${fmt(e.m - 1)} Gc` : undefined },
            { label: 'Mask', value: e.mask_interval !== undefined ? everyCycles(e.mask_interval) : undefined },
            { label: 'Peaks deleted', value: e.delete_interval !== undefined ? everyCycles(e.delete_interval) : undefined },
            { label: 'Share of peaks deleted', value: typeof e.delete_fraction === 'number' ? `${(100 * e.delete_fraction).toFixed(0)} %` : undefined },
            { label: 'Mask Gaussian sigma', value: e.mask_sigma !== undefined ? `${e.mask_sigma} A` : undefined },
            { label: 'Min. distance between mask peaks', value: e.min_distance !== undefined ? `${e.min_distance} A` : undefined },
            {
              label: 'Free lunch',
              value: e.free_lunch === undefined ? undefined
                : !e.free_lunch ? 'off'
                : e.free_lunch_d > 0 ? `to ${e.free_lunch_d} A, weight ${e.free_lunch_weight}`
                : `to d_min / ${e.free_lunch_factor}, weight ${e.free_lunch_weight}`,
              sub: e.free_lunch ? 'reflections beyond the data, phased by the model' : undefined,
            },
            {
              label: 'Early stop',
              value: e.stop_cycle === undefined ? undefined : e.stop_cycle ? `at cycle ${e.stop_cycle}` : 'off',
              sub: e.stop_cycle ? `if CC < ${e.stop_ratio} x the best earlier trial` : undefined,
            },
          ]))
        : e.free_lunch !== undefined
        ? h('div', {}, h('h4', { text: 'Free lunch before the density modification' }), tiles([
            { label: 'Free lunch', value: e.free_lunch ? 'on' : 'off' },
            e.free_lunch ? { label: 'Cycles', value: e.free_lunch_cycles } : null,
            e.free_lunch
              ? {
                  label: 'Extension',
                  value: e.free_lunch_d > 0 ? `to ${e.free_lunch_d} A` : `to d_min / ${e.free_lunch_factor}`,
                  sub: `weight ${e.free_lunch_weight}`,
                }
              : null,
          ].filter(Boolean)))
        : null,
      h('p', {
        class: 'explain',
        text:
          'E normalizes |F| by its expected value at that resolution, so that every reflection is on the scale of point atoms. ' +
          'Only the strong reflections take part in the triplet phase relations, and a fraction of them is the starting set.',
      })
    );
  }

  function panelSuperposition(step) {
    const e = step.extra || {};
    return panel(
      'Superposition vector',
      tiles([
        { label: 'Shift vector', value: vector(e.vector) },
        { label: 'Vector peak height', value: fmt(e.vector_height) },
        { label: 'Peaks kept', value: (step.peaks || []).length },
      ]),
      h('p', {
        class: 'explain',
        text:
          'The Patterson map is shifted by this vector and the minimum of the original and the shifted map is kept. ' +
          'Peaks that survive are atoms seen from both ends of the vector: two images of the structure, related by inversion through the vector midpoint.',
      })
    );
  }

  function panelSingleImage(step) {
    const e = step.extra || {};
    return panel(
      'One image',
      tiles([
        { label: 'Inversion correlation', value: fmt(e.inversion_correlation), note: 'how alike the superposition is to its inverse through the vector midpoint (1 = identical)' },
        { label: 'Peaks in the image', value: (step.peaks || []).length },
      ]),
      h('p', {
        class: 'explain',
        text:
          'The superposition holds the structure and its inverted copy. Keeping one peak of each inversion pair leaves a single image, ' +
          'which can start the phasing without the ambiguity of the two copies.',
      })
    );
  }

  /** The E-maps of the starts and the one the program chose: the highest
   *  CC when the run recorded CCs (dual-space recycling), else the lowest
   *  R_alpha (tangent formula), as in direct_methods_solve. */
  function approachRows() {
    const emaps = state.steps.filter((s) => /^emap_/.test(s.name));
    const byCc = emaps.some((s) => typeof (s.extra || {}).cc === 'number');
    let chosen = null;
    for (const s of emaps) {
      const e = s.extra || {};
      if (byCc) {
        if (typeof e.cc === 'number' && (chosen === null || e.cc > chosen.extra.cc)) chosen = s;
      } else if (typeof e.r_alpha === 'number' && (chosen === null || e.r_alpha < chosen.extra.r_alpha)) {
        chosen = s;
      }
    }
    return { emaps, chosen, byCc };
  }

  function panelApproaches(step) {
    const { emaps, chosen, byCc } = approachRows();
    if (emaps.length === 0) return null;
    const label = (s) => s.title.replace(/^E-map of the best\s*/i, '').replace(/\s*trial$/i, '');
    const rows = emaps.map((s) => {
      const e = s.extra || {};
      return h(
        'tr',
        {
          class: `clickable${step && s === step ? ' current' : ''}`,
          onclick: () => selectStep(state.steps.indexOf(s)),
        },
        h('td', {}, label(s), s === chosen ? h('span', { class: 'badge', text: 'chosen' }) : null),
        h('td', { class: 'num', text: String(e.trials ?? '') }),
        byCc ? h('td', { class: 'num', text: String(e.stopped_early ?? '') }) : null,
        h('td', { class: 'num', text: String(e.best_trial ?? '') }),
        h('td', { class: 'num', text: String(e.phased ?? '') }),
        byCc ? h('td', { class: 'num', text: fmt(e.cc, 3) }) : null,
        h('td', { class: 'num', text: fmt(e.r_alpha, 3) }),
        h('td', { class: 'num', text: fmt(e.abs_fom, 3) }),
        h('td', { class: 'num', text: s.rms ? (s.maximum / s.rms).toFixed(1) : '' })
      );
    });
    return panel(
      'Starting approaches compared',
      h(
        'div',
        { class: 'table-wrap' },
        h(
          'table',
          { class: 'data' },
          h(
            'thead',
            {},
            h(
              'tr',
              {},
              h('th', { text: 'start' }),
              h('th', { class: 'num', text: 'trials' }),
              byCc ? h('th', { class: 'num', text: 'stopped early', title: 'trials ended early because their CC lagged far behind the earlier trials' }) : null,
              h('th', { class: 'num', text: 'best trial' }),
              h('th', { class: 'num', text: 'phased' }),
              byCc ? h('th', { class: 'num', text: 'CC', title: 'correlation of the observed G0 with Gc of the final density: higher is better' }) : null,
              h('th', { class: 'num', text: 'R_alpha', title: byCc ? 'triplet consistency of the final phases (for comparison)' : 'disagreement between the triplet estimates and the phases: lower is better' }),
              h('th', { class: 'num', text: 'ABSFOM', title: 'absolute figure of merit: close to 1 for a correct set' }),
              h('th', { class: 'num', text: 'max / rms', title: 'highest E-map peak over the map rms' })
            )
          ),
          h('tbody', {}, rows)
        )
      ),
      h('p', {
        class: 'explain',
        text: byCc
          ? 'Each approach refines its trial phase sets by dual-space recycling and keeps the one with the highest CC. The approach with the highest CC goes on to symmetry recovery.'
          : 'Each approach refines many trial phase sets with the tangent formula and keeps its best. The approach with the lowest R_alpha goes on to symmetry recovery.',
      })
    );
  }

  function panelDualSpace(step) {
    const e = step.extra || {};
    // the free lunch of direct methods: recycling with m = 1 on the best solution
    const lunch = /^dual_space_free_lunch_/.test(step.name);
    const prefix = step.name.replace(/_(start|cycle_\d+)$/, '');
    const cycles = state.steps.filter((s) => s.name.startsWith(prefix + '_cycle_'));
    const start = /_start$/.test(step.name);
    const extended = (x) =>
      x.free_lunch > 0 ? `${x.free_lunch} reflections, to ${fmt(x.free_lunch_d, 3)} A` : 'off';
    const box = panel(
      lunch
        ? (start ? 'Free lunch: the best tangent-formula solution' : 'Free lunch cycle')
        : (start ? 'Start of the recycling' : 'Dual-space cycle'),
      start
        ? tiles(lunch
          ? [
              { label: 'Reflections phased', value: e.phased !== undefined ? `${e.phased} of ${e.reflections}` : undefined },
              { label: 'Cycles', value: e.cycles },
              { label: 'Extended reflections', value: e.free_lunch !== undefined ? extended(e) : undefined },
              { label: 'Weight of the extension', value: e.free_lunch_weight },
            ]
          : [
              { label: 'Reflections phased at the start', value: e.phased !== undefined ? `${e.phased} of ${e.reflections}` : undefined },
              { label: 'Cycles', value: e.cycles },
              { label: 'Mask', value: e.mask_interval !== undefined ? everyCycles(e.mask_interval) : undefined },
              { label: 'Peaks deleted', value: e.delete_interval !== undefined ? everyCycles(e.delete_interval) : undefined },
              { label: 'Share of peaks deleted', value: typeof e.delete_fraction === 'number' ? `${(100 * e.delete_fraction).toFixed(0)} %` : undefined },
              { label: 'Free lunch', value: e.free_lunch !== undefined ? extended(e) : undefined },
            ])
        : tiles([
            { label: 'Cycle', value: e.cycle },
            { label: 'CC(G0, Gc)', value: fmt(e.cc, 4), note: 'correlation of the observed amplitudes with those of the model at the start of this cycle' },
            { label: 'Peaks in the mask', value: e.peaks_kept !== undefined ? `${e.peaks_kept} of ${e.peaks_found}` : undefined },
            lunch
              ? { label: 'Deleted at random', value: 'none (free lunch)' }
              : { label: 'Deleted at random', value: e.last ? 'none (last cycle)' : e.deleted, note: 'shown as hollow dashed circles' },
            { label: 'Coefficients', value: e.m !== undefined ? (e.m === 1 ? 'G0 with the model phases' : `${fmt(e.m)} G0 - ${fmt(e.m - 1)} Gc`) : undefined },
          ])
    );
    if (cycles.length > 1) {
      const charts = h('div', { class: 'charts' });
      J.lineChart(charts, {
        title: 'CC(G0, Gc) at each mask',
        xLabel: 'cycle',
        points: cycles.map((s) => ({ x: s.extra.cycle, y: s.extra.cc })),
        current: start ? undefined : e.cycle,
        format: (v) => v.toFixed(3),
        onSelect: (cycle) => {
          const s = cycles.find((c) => c.extra.cycle === cycle);
          if (s) selectStep(state.steps.indexOf(s));
        },
      }, tooltip);
      box.appendChild(charts);
    }
    box.appendChild(
      h('p', {
        class: 'explain',
        text: lunch
          ? (start
            ? 'The E-map of the best tangent-formula solution. Before the density modification, the free lunch sharpens it: each cycle the density ' +
              'is multiplied by a mask of Gaussians on its peaks, transformed back, and reflections beyond the resolution of the data take the ' +
              'amplitudes and phases of this model. They are added to the next density, the measured ones keep their amplitudes G0 with the model phases.'
            : 'The density of G0 with the model phases plus the extended reflections, multiplied by a mask of unit-volume Gaussians on its highest ' +
              'peaks (no random deletion). The extended reflections only build these maps: at the end they are dropped, and the improved phases of ' +
              'the measured reflections go on to the symmetry recovery.')
          : start
          ? 'Only the starting set is phased, so this first density is noisy. Each cycle takes the structure factors Gc of the current density, ' +
            'builds new coefficients m G0 - (m-1) Gc with the model phases and computes a new density from them.' +
            (e.free_lunch > 0 ? ' With the free lunch, reflections beyond the data take amplitudes and phases from the model and are added to every density.' : '')
          : 'Each cycle the density is multiplied by a mask: a Gaussian of unit volume on each of its highest peaks, so that density ' +
            'away from atom-like peaks is suppressed. Every few cycles a random fraction of the peaks is left out, which lets wrong peaks drop away and correct ones ' +
            'return in later cycles. The last mask keeps every peak. These maps replay the best trial of the chosen start.',
      })
    );
    return box;
  }

  function panelSymmetry(step) {
    const e = step.extra || {};
    const ops = Array.isArray(e.operations) ? e.operations : [];
    const box = panel(
      'Origin and hand',
      tiles([
        { label: 'Origin shift t', value: vector(e.origin_shift), note: "x' = s x + t" },
        { label: 'Hand', value: e.inverted ? 'inverted (s = -1)' : 'as found (s = +1)' },
        { label: 'Consistency', value: fmt(e.consistency, 3), note: 'how well the shifted phases obey the space group (1 = exactly)' },
      ])
    );
    if (ops.length) {
      box.appendChild(h('h4', { text: 'Operation scores' }));
      J.barList(box, ops.map((o) => ({ label: o.op, value: Number(o.score) })), { max: 1, format: (v) => v.toFixed(3) });
    }
    box.appendChild(
      h('p', {
        class: 'explain',
        text:
          'Phases solved in P1 sit at an arbitrary origin. Each space-group operation predicts a phase relation between equivalent reflections; ' +
          'the origin shift t (and hand s) that best satisfies all of them puts the solution into the space group.',
      })
    );
    return box;
  }

  function panelDensity(step) {
    const cycles = state.steps.filter((s) => /^density_cycle_/.test(s.name));
    const e = step ? step.extra || {} : {};
    const box = panel(
      'Density modification',
      step
        ? tiles([
            { label: 'Cycle', value: e.cycle },
            { label: 'Phased reflections', value: e.phased_reflections },
            { label: 'Negative density set to zero', value: typeof e.negative_fraction === 'number' ? `${(100 * e.negative_fraction).toFixed(1)} %` : undefined },
            { label: 'Highest density', value: fmt(step.maximum) },
          ])
        : null
    );
    if (cycles.length > 1) {
      const charts = h('div', { class: 'charts' });
      const pick = (cycle) => {
        const s = cycles.find((c) => (c.extra || {}).cycle === cycle);
        if (s) selectStep(state.steps.indexOf(s));
      };
      J.lineChart(charts, {
        title: 'Highest density',
        xLabel: 'cycle',
        points: cycles.map((s) => ({ x: s.extra.cycle, y: s.maximum })),
        current: step ? e.cycle : undefined,
        yMin: 0,
        onSelect: pick,
      }, tooltip);
      J.lineChart(charts, {
        title: 'Negative density set to zero (% of the map)',
        xLabel: 'cycle',
        points: cycles.map((s) => ({ x: s.extra.cycle, y: 100 * s.extra.negative_fraction })),
        current: step ? e.cycle : undefined,
        yMin: 0,
        format: (v) => `${v.toFixed(1)}`,
        onSelect: pick,
      }, tooltip);
      J.lineChart(charts, {
        title: 'Phased reflections',
        xLabel: 'cycle',
        points: cycles.map((s) => ({ x: s.extra.cycle, y: s.extra.phased_reflections })),
        current: step ? e.cycle : undefined,
        yMin: 0,
        format: (v) => String(Math.round(v)),
        onSelect: pick,
      }, tooltip);
      box.appendChild(charts);
    }
    box.appendChild(
      h('p', {
        class: 'explain',
        text:
          'Cycle 0 is the density from the symmetry-averaged phases. Each cycle sets the negative density to zero (real electron density is never negative), ' +
          'computes new phases from the modified map - including the weak reflections that had none - and averages them over the symmetry again.',
      })
    );
    return box;
  }

  function panelAsu(step) {
    const e = step.extra || {};
    return panel(
      'Peak search',
      tiles([
        { label: 'Peaks', value: (step.peaks || []).length },
        { label: 'Atoms in the cell', value: e.atoms_in_cell },
        { label: 'Integration sphere', value: e.sphere_radius !== undefined ? `${e.sphere_radius} A` : undefined },
        { label: 'Minimum separation', value: e.min_distance !== undefined ? `${e.min_distance} A` : undefined },
      ]),
      h('p', {
        class: 'explain',
        text:
          'Peaks are taken by height until their symmetry copies fill the expected number of atoms in the cell; peaks closer than the minimum separation ' +
          'count once. Each peak is weighted by the density integrated in a sphere around it.',
      })
    );
  }

  function composition(peaks) {
    const counts = new Map();
    for (const p of peaks) if (p.element) counts.set(p.element, (counts.get(p.element) || 0) + 1);
    return h(
      'div',
      { class: 'composition' },
      Array.from(counts.entries()).map(([el, n]) => {
        const e = J.element(el);
        return h('span', { class: 'element' }, h('span', { class: 'dot', style: `background:${e ? e.color : '#999'}` }), `${el} × ${n}`);
      })
    );
  }

  function panelAtoms(step) {
    const e = step.extra || {};
    return panel(
      'Atom identification',
      tiles([
        { label: 'Scale set by', value: e.method },
        e.reference_element ? { label: 'Reference element', value: e.reference_element } : null,
        typeof e.exponent === 'number'
          ? { label: 'Proportionality', value: `integral = ${fmt(e.k, 3)} × Z^${fmt(e.exponent, 2)}`, sub: `${e.options_tried} options tried` }
          : { label: 'Scale (Z per unit integral)', value: fmt(e.scale, 2) },
        e.heavy !== undefined ? { label: 'Heavy atoms under the rule', value: e.heavy, sub: `Z ratio ≥ ${fmt(e.heavy_ratio, 2)} → different elements` } : null,
        e.unlisted ? { label: 'Elements not in SFAC', value: e.unlisted, sub: 'used only because no listed element fits' } : null,
        { label: 'Reference peaks', value: e.reference_peaks },
        { label: 'Dropped (too close)', value: e.dropped },
        { label: 'Similarity threshold', value: e.similarity },
      ].filter(Boolean)),
      composition(displayPeaks(step, false)),
      h('p', {
        class: 'explain',
        text:
          'A group of peaks of known chemistry (a carbon network, a boron cage, oxyanions; failing those, the strongest peak, tried as each element the ' +
          'input lists) anchors the relation between integral and atomic number, integral = k × Z^p. The exponent p is fitted: heavy atoms integrate ' +
          'to more than their Z alone would give. Light peaks get the nearest listed element. Among the heavy peaks a smaller integral never gets a ' +
          'heavier element, and a peak with about half the estimated Z of another never gets the same element; of the combinations that obey this, ' +
          'the one that fits best wins, with the elements of the input preferred over any other.',
      })
    );
  }

  /* Least-squares refinement and the Uiso check of the elements. */
  function panelRefinement(step) {
    const e = step.extra || {};
    const peaks = displayPeaks(step, false);
    const u = Array.isArray(e.u_iso) ? e.u_iso : [];
    const uRef = Array.isArray(e.u_ref) ? e.u_ref : [];
    const before = Array.isArray(e.initial_element) ? e.initial_element : [];
    const r1 = Array.isArray(e.round_r1) ? e.round_r1 : [];
    const wr2 = Array.isArray(e.round_wr2) ? e.round_wr2 : [];
    const changes = Array.isArray(e.round_changes) ? e.round_changes : [];
    const killedRound = Array.isArray(e.round_killed) ? e.round_killed : [];
    const addedRound = Array.isArray(e.round_added) ? e.round_added : [];
    const atomsRound = Array.isArray(e.round_atoms) ? e.round_atoms : [];
    const addedPeak = Array.isArray(e.added_peak) ? e.added_peak : [];
    const killed = Array.isArray(e.killed) ? e.killed : [];
    const changed = e.heavier + e.lighter;
    // older runs lack these
    const minE = typeof e.min_electrons === 'number' ? e.min_electrons : 1;
    const maxRounds = typeof e.max_rounds === 'number' ? e.max_rounds : 10;
    const box = panel(
      'Refinement and element check',
      tiles([
        { label: 'R1', value: fmt(e.r1, 4), sub: 'Fo > 4σ(Fo)' },
        { label: 'wR2', value: fmt(e.wr2, 4), sub: `GooF ${fmt(e.gof, 2)}` },
        { label: 'Rounds', value: e.rounds, sub: `at least ${e.min_rounds}; ${e.cycles} cycles in all` },
        { label: 'Model', value: `${e.atoms} atoms`, sub: `${e.parameters} parameters, ${e.reflections} reflections, ${e.full_matrix ? 'full-matrix least squares' : 'gradient method (blocks per atom)'}` },
        { label: 'Elements changed', value: changed, sub: `${e.heavier} heavier, ${e.lighter} lighter` },
        { label: 'Changes tested', value: e.tests, sub: `${e.rejected} rejected: the fit did not improve` },
        e.added !== undefined ? { label: 'Atoms added', value: e.added, sub: `difference-map peaks > ${fmt(minE, 1)} e that lowered wR2` } : null,
        { label: 'Atoms killed', value: e.removed, sub: 'at impossible distances' },
        e.residual_max !== undefined
          ? { label: 'Residual peaks', value: e.residual_peaks, sub: `> ${fmt(minE, 1)} e; map ${fmt(e.residual_max, 2)} / ${fmt(e.residual_min, 2)} e/A³` }
          : null,
      ].filter(Boolean))
    );
    if (r1.length > 1) {
      const charts = h('div', { class: 'charts' });
      const note = (i) => {
        const parts = [];
        if (changes[i]) parts.push(`${changes[i]} element change${changes[i] > 1 ? 's' : ''}`);
        if (killedRound[i]) parts.push(`${killedRound[i]} killed`);
        if (addedRound[i]) parts.push(`${addedRound[i]} added`);
        return parts.length ? parts.join(', ') + ' in this round' : 'no change to the model';
      };
      J.lineChart(charts, {
        title: 'R1 by round',
        xLabel: 'round',
        points: r1.map((v, i) => ({ x: i + 1, y: v, label: note(i) })),
        yMin: 0,
        format: (v) => v.toFixed(3),
      }, tooltip);
      J.lineChart(charts, {
        title: 'wR2 by round',
        xLabel: 'round',
        points: wr2.map((v, i) => ({ x: i + 1, y: v, label: note(i) })),
        yMin: 0,
        format: (v) => v.toFixed(3),
      }, tooltip);
      if (atomsRound.length > 1 && atomsRound.some((v) => v !== atomsRound[0])) {
        J.lineChart(charts, {
          title: 'Atoms in the model by round',
          xLabel: 'round',
          points: atomsRound.map((v, i) => ({ x: i + 1, y: v, label: note(i) })),
          yMin: 0,
          format: (v) => String(Math.round(v)),
        }, tooltip);
      }
      box.appendChild(charts);
    }
    // per atom: element before and after, Uiso against the neighbours
    const rows = peaks
      .filter((p) => !p.deleted)
      .map((p) => {
        const i = p.index - 1;
        const was = before[i] || null;
        const now = p.element;
        if (addedPeak[i] === 2) return null; /* residual peak: own table */
        if (!was && !now) return null;
        const ui = typeof u[i] === 'number' ? u[i] : null;
        const ur = typeof uRef[i] === 'number' ? uRef[i] : null;
        let status = '';
        if (killed[i]) status = 'killed: impossible distance';
        else if (addedPeak[i] === 1) status = `added from the difference map (${fmt(p.raw.value, 2)} e)`;
        else if (was && !now) status = 'killed';
        else if (was && now && was !== now) status = `was ${was}`;
        return h(
          'tr',
          { class: status ? 'highlight' : null },
          h('td', { class: 'num', text: String(p.index) }),
          h('td', {}, now ? h('span', { class: 'dot', style: `background:${p.color}` }) : null, p.label),
          h('td', { text: was || '' }),
          h('td', { class: 'num', text: ui !== null ? ui.toFixed(4) : '' }),
          h('td', { class: 'num', text: ur !== null ? ur.toFixed(4) : '' }),
          h('td', { class: 'num', text: ui !== null && ur !== null && ur > 0.001 ? (ui / ur).toFixed(2) : '' }),
          h('td', { text: status })
        );
      })
      .filter(Boolean);
    if (rows.length) {
      box.appendChild(
        h(
          'details',
          { class: 'panel', open: true },
          h('summary', { text: 'Atoms after refinement' }),
          h(
            'div',
            { class: 'table-wrap' },
            h(
              'table',
              { class: 'data' },
              h(
                'thead',
                {},
                h(
                  'tr',
                  {},
                  h('th', { text: '#' }),
                  h('th', { text: 'atom' }),
                  h('th', { text: 'before', title: 'element from the integrated density' }),
                  h('th', { class: 'num', text: 'Uiso (A²)' }),
                  h('th', { class: 'num', text: 'neighbours', title: 'median Uiso of the bonded neighbours at the last check (terminal atoms: their siblings, or the parent x 1.4)' }),
                  h('th', { class: 'num', text: 'ratio' }),
                  h('th', { text: 'change' })
                )
              ),
              h('tbody', {}, rows)
            )
          )
        )
      );
    }
    // the residual peaks of the final difference map
    const residual = peaks.filter((p) => !p.deleted && addedPeak[p.index - 1] === 2);
    if (residual.length) {
      box.appendChild(
        h(
          'details',
          { class: 'panel', open: true },
          h('summary', { text: `Residual difference-map peaks above ${fmt(minE, 1)} e (${residual.length})` }),
          h(
            'div',
            { class: 'table-wrap' },
            h(
              'table',
              { class: 'data' },
              h(
                'thead',
                {},
                h(
                  'tr',
                  {},
                  h('th', { text: '#' }),
                  ['x', 'y', 'z'].map((n) => h('th', { class: 'num', text: n })),
                  h('th', { class: 'num', text: 'electrons', title: 'difference density integrated within 0.7 A' }),
                  h('th', { class: 'num', text: 'height (e/A³)' })
                )
              ),
              h(
                'tbody',
                {},
                residual.map((p) =>
                  h(
                    'tr',
                    {},
                    h('td', { class: 'num', text: String(p.index) }),
                    p.f.map((x) => h('td', { class: 'num', text: x.toFixed(4) })),
                    h('td', { class: 'num', text: fmt(p.raw.value, 2) }),
                    h('td', { class: 'num', text: fmt(p.raw.height, 2) })
                  )
                )
              )
            )
          )
        )
      );
    }
    box.appendChild(
      h('p', {
        class: 'explain',
        text:
          'The atoms are refined against the measured intensities: positions and an isotropic displacement parameter Uiso per atom, ' +
          'by least squares with standard scattering factors. Uiso absorbs a wrong number of electrons: an atom given too few sharpens ' +
          `(Uiso much smaller than its neighbours, below ${fmt(e.heavier_ratio, 2)} × theirs) and is made one listed element heavier; ` +
          `one given too many spreads out (above ${fmt(e.lighter_ratio, 2)} ×) and is made lighter. Each round also kills atoms at ` +
          'impossible distances (much closer than a bond, adrift in empty space, or spread out of existence), and tries the peaks of the ' +
          `difference map Fo − Fc holding more than ${fmt(minE, 1)} electron as new atoms. Every element change and every new ` +
          'atom is tested: refined alone against a refinement without it, and kept only if wR2 improves. Rounds repeat at least ' +
          `${e.min_rounds} times and at most ${maxRounds}, longer while the model changes or the fit still improves. The peaks still ` +
          'above that threshold in the final difference map are listed as Q-peaks.',
      })
    );
    return box;
  }

  function panelStructure(step) {
    const links = ((step.extra || {}).links || []).filter((l) => Array.isArray(l) && l.length >= 3);
    const peaks = displayPeaks(step, false);
    const label = (i) => (peaks[i - 1] ? peaks[i - 1].label : `#${i}`);
    return panel(
      'Structure building',
      composition(peaks),
      links.length
        ? h(
            'div',
            { class: 'table-wrap' },
            h(
              'table',
              { class: 'data' },
              h('thead', {}, h('tr', {}, h('th', { text: 'order' }), h('th', { text: 'atom' }), h('th', { text: 'joined to' }), h('th', { class: 'num', text: 'distance (A)' }))),
              h('tbody', {}, links.map((l, k) => h('tr', {}, h('td', { class: 'num', text: String(k + 2) }), h('td', { text: label(l[0]) }), h('td', { text: label(l[1]) }), h('td', { class: 'num', text: Number(l[2]).toFixed(3) }))))
            )
          )
        : null,
      h('p', {
        class: 'explain',
        text:
          'Starting from the first atom, the shortest symmetry contact between a placed and an unplaced atom is found, and the unplaced atom moves to that ' +
          'symmetry image. Repeating this joins the asymmetric unit into molecules. Contacts longer than a bond are drawn dashed in the 3D view.',
      })
    );
  }

  /* The free lunch: the extension summary and the three densities of the
     last cycle (data only, extension only, both). */
  const FREE_LUNCH_PARTS = [
    ['free_lunch_data_only', 'Data only'],
    ['free_lunch_extension_only', 'Extension only'],
    ['free_lunch_with_extension', 'Data + extension'],
  ];

  function panelFreeLunch(step) {
    const e = step.extra || {};
    const goto = (name) => {
      const k = state.steps.findIndex((s) => s.name === name);
      if (k >= 0) selectStep(k);
    };
    // switch between the three densities of the same cycle
    const switcher = h(
      'div',
      { class: 'toolbar', role: 'group', 'aria-label': 'Density shown' },
      FREE_LUNCH_PARTS.filter(([name]) => state.steps.some((s) => s.name === name)).map(([name, label]) =>
        h('button', {
          class: `button${name === step.name ? ' primary' : ''}`,
          'aria-pressed': String(name === step.name),
          onclick: () => goto(name),
          text: label,
        })
      )
    );
    if (step.name === 'free_lunch_extension') {
      const box = panel(
        'Free lunch: the extension',
        tiles([
          { label: 'Extended reflections', value: e.free_lunch, note: 'reflections beyond the data, one of each Friedel pair' },
          { label: 'Data limit', value: e.d_min !== undefined ? `${fmt(e.d_min, 3)} A` : undefined, note: 'd_min of the strong reflections' },
          { label: 'Extended to', value: e.free_lunch_d !== undefined ? `${fmt(e.free_lunch_d, 3)} A` : undefined },
          { label: 'Weight', value: e.free_lunch_weight, sub: 'rms of the extension / rms G0 of the outer data shell' },
          { label: 'rms G0, outer data shell', value: fmt(e.outer_rms, 3) },
        ])
      );
      const charts = h('div', { class: 'charts' });
      const shells = Array.isArray(e.shells) ? e.shells : [];
      if (shells.length > 1) {
        J.lineChart(charts, {
          title: 'Mean amplitude by resolution',
          xLabel: '1/d (1/A)',
          points: shells.map((s) => ({
            x: +s.s.toFixed(3),
            y: s.mean,
            hollow: s.extended,
            label: `d = ${fmt(s.d, 2)} A, ${s.n} reflections, ${s.extended ? 'extension (from the model)' : 'measured G0'}`,
          })),
          yMin: 0,
          divider: e.d_min ? { x: 1 / e.d_min, label: 'data limit' } : undefined,
          format: (v) => v.toFixed(2),
        }, tooltip);
      }
      const ratio = Array.isArray(e.model_ratio) ? e.model_ratio : [];
      if (ratio.length > 1) {
        J.lineChart(charts, {
          title: 'High-resolution content of the model',
          xLabel: 'cycle',
          points: ratio.map((v, i) => ({ x: i + 1, y: v, label: 'rms Gc beyond the data / rms G0 of the outer data shell' })),
          yMin: 0,
          format: (v) => v.toFixed(2),
        }, tooltip);
      }
      box.appendChild(charts);
      box.appendChild(h('h4', { text: 'The densities of the last cycle' }));
      box.appendChild(switcher);
      box.appendChild(
        h('p', {
          class: 'explain',
          text:
            'Filled markers: the measured amplitudes G0. Open markers, beyond the data limit: the amplitudes the model gives the extended reflections, ' +
            'scaled to the weight times the outer data shell. The second chart shows how much the model itself contains beyond the data, before that ' +
            'scaling: rms Gc of the extended reflections over rms G0 of the outer data shell. It is 0 in the first cycle, whose density has no detail ' +
            'beyond the data, and appears once the peak mask has made the density atom-like. ' +
            'The three densities show the last cycle with the data only, the extension only, and both.',
        })
      );
      return box;
    }
    const labels = { data_only: 'Measured data only', extension_only: 'Extended reflections only', with_extension: 'Data and extension' };
    const resolution = (part) =>
      part === 'data_only' ? `to ${fmt(e.d_min, 3)} A`
        : part === 'extension_only' ? `${fmt(e.d_min, 3)} to ${fmt(e.free_lunch_d, 3)} A`
        : `to ${fmt(e.free_lunch_d, 3)} A`;
    return panel(
      'Free lunch: density of the last cycle',
      tiles([
        { label: 'Shown', value: labels[e.part] || e.part },
        { label: 'Resolution', value: e.part && e.d_min !== undefined ? resolution(e.part) : undefined },
        { label: 'Cycle', value: e.cycle },
        { label: 'Extended reflections', value: e.part === 'data_only' ? 'left out' : e.free_lunch },
      ]),
      switcher,
      h('p', {
        class: 'explain',
        text:
          'Switch between the three to compare: the same phases and coefficients, with and without the reflections beyond the data. ' +
          'Sharper, better separated peaks with the extension are what the free lunch is for (its sharp cut-off adds ripples of its own around strong ' +
          'peaks); the peak mask of this cycle is built on the combined density.',
      })
    );
  }

  const PANELS = [
    [/^free_lunch_/, panelFreeLunch],
    [/^strong_reflections$/, panelStrong],
    [/^superposition_\d+$/, panelSuperposition],
    [/^single_image_\d+$/, panelSingleImage],
    [/^dual_space_/, panelDualSpace],
    [/^emap_/, panelApproaches],
    [/^symmetry$/, panelSymmetry],
    [/^density_cycle_/, panelDensity],
    [/^asu_peaks$/, panelAsu],
    [/^atoms$/, panelAtoms],
    [/^refinement$/, panelRefinement],
    [/^structure$/, panelStructure],
  ];

  /* ------------------------------------------------------------------ */
  /* Pages                                                              */
  /* ------------------------------------------------------------------ */

  function renderOverview() {
    ++renderToken;
    current = null;
    const m = state.manifest;
    const method = J.METHODS[state.method.key];
    const maps = state.steps.filter((s) => s.map).length;
    const cell = m.cell.map((v, i) => (i < 3 ? `${fmt(v, 3)}` : `${fmt(v, 2)}°`));
    const procedure = state.tabs
      .filter((t) => t.id !== 'overview')
      .map((t, k) =>
        h(
          'li',
          {},
          h(
            'button',
            { class: `stage${t.steps.length ? '' : ' empty'}`, onclick: () => selectTab(t.id) },
            h('span', { class: 'stage-num', text: String(k + 1) }),
            h('span', { class: 'stage-label', text: t.label }),
            h('span', { class: 'stage-count', text: t.steps.length ? `${t.steps.length} step${t.steps.length > 1 ? 's' : ''}` : 'not recorded' })
          )
        )
      );
    const content = $('#content');
    const strong = state.steps.find((s) => s.name === 'strong_reflections');
    const symmetry = state.steps.find((s) => s.name === 'symmetry');
    const atoms = state.steps.find((s) => s.name === 'atoms');
    const refinement = state.steps.find((s) => s.name === 'refinement');
    const density = state.steps.some((s) => /^density_cycle_/.test(s.name));
    fill(content, 
      h(
        'section',
        { class: 'hero' },
        h('p', { class: 'eyebrow', text: 'Solution method' }),
        h('h2', { text: state.method.label }),
        h('p', { class: 'lede', text: method ? method.summary : 'This viewer does not know the method; the steps are grouped by their names.' }),
        h(
          'p',
          { class: 'muted small' },
          state.method.source === 'manifest'
            ? `Detected from the "method" field of steps.json ("${state.method.raw}").`
            : state.method.source === 'steps'
              ? 'steps.json has no "method" field (an older run); the method was inferred from the step names.'
              : 'steps.json names no method and the step names match none that this viewer knows.'
        )
      ),
      tiles([
        { label: 'Input', value: (m.source || '').split(/[\\/]/).pop() || '-', note: m.source },
        { label: 'Cell (a, b, c)', value: cell.slice(0, 3).join('  ') + ' A' },
        { label: 'Cell (alpha, beta, gamma)', value: cell.slice(3).join('  ') },
        { label: 'Symmetry operations', value: (m.symmetry_operations || []).length, note: (m.symmetry_operations || []).join('   ') },
        { label: 'Steps recorded', value: state.steps.length, sub: `${maps} with a 3D map` },
      ]),
      panel('Procedure', h('ol', { class: 'procedure' }, procedure)),
      strong ? panelStrong(strong) : null,
      approachRows().emaps.length ? panelApproaches(null) : null,
      symmetry ? panelSymmetry(symmetry) : null,
      density ? panelDensity(null) : null,
      atoms ? panelAtoms(atoms) : null,
      refinement ? panelRefinement(refinement) : null,
      (m.symmetry_operations || []).length
        ? panel('Space-group operations', h('div', { class: 'ops' }, m.symmetry_operations.map((op) => h('code', { text: op }))))
        : null
    );
    content.scrollTop = 0;
  }

  function renderEmptyTab(tab) {
    ++renderToken;
    current = null;
    fill($('#content'), 
      h(
        'section',
        { class: 'hero' },
        h('p', { class: 'eyebrow', text: state.method.label }),
        h('h2', { text: tab.label }),
        h('p', { class: 'lede', text: TAB_ABOUT[tab.id] || '' }),
        h('p', { class: 'muted', text: 'This run did not record a step for this stage.' })
      )
    );
  }

  function renderStep(index) {
    const token = ++renderToken;
    const step = state.steps[index];
    const tab = tabOf(index);
    const content = $('#content');
    const note = J.FRAME_NOTES[step.frame];
    const special = PANELS.find(([re]) => re.test(step.name));
    const canMove = step.frame === 'P1 solution' && step.map && state.transform;
    const moved = canMove && view.spaceGroupFrame;
    // the built structure shows its atoms only, no Q-peaks
    const peaks = displayPeaks(step, moved).filter((p) => step.name !== 'structure' || p.element);
    const background = J.backgroundMap(state.steps, index, state.transform);
    const hasViews = background || peaks.length > 0;

    fill(content, 
      h(
        'header',
        { class: 'step-head' },
        h('p', { class: 'eyebrow' }, `${tab ? tab.label : ''} · step ${step.step} of ${state.steps.length}`),
        h('h2', { text: step.title }),
        h('div', { class: 'step-meta' }, frameChip(step.frame), h('code', { class: 'step-name', text: step.name }))
      ),
      step.description ? h('p', { class: 'lede', text: step.description }) : null,
      note ? h('p', { class: 'frame-note' }, h('b', { text: 'Coordinates. ' }), note) : null,
      hasViews ? h('div', { id: 'viewers', class: 'viewers' }) : null,
      special ? special[1](step) : null,
      peaksTable(step, peaks),
      rawValues(step, !special)
    );
    content.scrollTop = 0;
    if (!hasViews) {
      current = null;
      return;
    }
    current = { step, index, peaks, moved, canMove, background, map: null, mapStep: null, token };
    buildViewers();
    if (!background) {
      updateViews();
      return;
    }
    const mapIndex = state.steps.indexOf(background.step);
    const promise = background.transform || moved
      ? spaceGroupMap(mapIndex, background.transform || state.transform)
      : stepMap(mapIndex);
    $('#map-status').textContent = 'Loading the map ...';
    promise.then(
      (map) => {
        if (token !== renderToken) return;
        current.map = map;
        current.mapStep = background.step;
        if (!view.indexLocked) view.index = strongestSection(map, peaks);
        view.index = J.wrapGrid(view.index, map.size[{ x: 0, y: 1, z: 2 }[view.plane]]);
        updateViews();
      },
      (error) => {
        if (token !== renderToken) return;
        console.error(error);
        $('#map-status').textContent = `Map not available: ${error.message}`;
        $('#map-status').classList.add('error');
        updateViews();
      }
    );
  }

  /** The section through the strongest peak (or the highest map point). */
  function strongestSection(map, peaks) {
    const k = { x: 0, y: 1, z: 2 }[view.plane];
    if (peaks.length) return J.wrapGrid(Math.round(peaks[0].f[k] * map.sampling[k] - map.start[k]), map.size[k]);
    let best = 0;
    for (let i = 1; i < map.data.length; ++i) if (map.data[i] > map.data[best]) best = i;
    const ix = best % map.size[0], iy = Math.floor(best / map.size[0]) % map.size[1], iz = Math.floor(best / (map.size[0] * map.size[1]));
    return [ix, iy, iz][k];
  }

  /* ------------------------------------------------------------------ */
  /* Viewers                                                            */
  /* ------------------------------------------------------------------ */

  let slice = null, view3d = null;

  function control(label, input, extra) {
    return h('label', { class: 'control' }, h('span', { text: label }), input, extra || null);
  }

  function buildViewers() {
    const c = current;
    const box = $('#viewers');
    const onChange = (apply) => (event) => {
      apply(event.target);
      updateViews();
    };
    const hasMap = Boolean(c.background);
    const sectionPanel = hasMap
      ? h(
          'figure',
          { class: 'panel viewer' },
          h('figcaption', {}, h('span', { class: 'viewer-title', text: 'Section' }), h('span', { id: 'section-readout', class: 'muted small' })),
          h('div', { class: 'canvas-box' }, h('canvas', { id: 'slice-canvas', 'aria-label': 'Section through the map' })),
          h(
            'div',
            { class: 'legend' },
            h('span', { id: 'legend-lo', class: 'small muted' }),
            h('span', { id: 'legend-bar', class: 'legend-bar' }),
            h('span', { id: 'legend-hi', class: 'small muted' })
          ),
          h(
            'div',
            { class: 'controls' },
            control(
              'Section',
              h(
                'select',
                { id: 'plane', onchange: onChange((t) => { view.plane = t.value; view.indexLocked = false; view.index = current.map ? strongestSection(current.map, current.peaks) : 0; }) },
                ['z', 'y', 'x'].map((p) => h('option', { value: p, selected: p === view.plane || null, text: `${c.step.frame && c.step.frame.startsWith('Patterson') ? { x: 'u', y: 'v', z: 'w' }[p] : p} = const` }))
              )
            ),
            control(
              'Level',
              h('input', { id: 'index', type: 'range', min: 0, max: 1, value: 0, oninput: onChange((t) => { view.index = Number(t.value); view.indexLocked = true; }) })
            ),
            h('button', { class: 'small-button', title: 'Section through the strongest peak', onclick: () => { view.indexLocked = false; if (current.map) view.index = strongestSection(current.map, current.peaks); updateViews(); }, text: 'Strongest peak' }),
            control(
              'Colours',
              h(
                'select',
                { onchange: onChange((t) => (view.colormap = t.value)) },
                [['auto', 'Automatic'], ['sequential', 'Blue (magnitude)'], ['diverging', 'Blue-red (signed)'], ['grey', 'Grey']].map(([v, t]) =>
                  h('option', { value: v, selected: v === view.colormap || null, text: t })
                )
              )
            ),
            control('Saturate at', h('input', { type: 'number', min: 0.5, max: 100, step: 0.5, value: view.clip, onchange: onChange((t) => (view.clip = Math.max(0.5, Number(t.value) || 8))) }), h('span', { class: 'unit', text: 'rms' })),
            control('Contours', h('input', { type: 'checkbox', checked: view.contours || null, onchange: onChange((t) => (view.contours = t.checked)) })),
            control('every', h('input', { type: 'number', min: 0.5, max: 50, step: 0.5, value: view.contourSigma, onchange: onChange((t) => (view.contourSigma = Math.max(0.5, Number(t.value) || 3))) }), h('span', { class: 'unit', text: 'rms' })),
            control('Peaks within', h('input', { type: 'number', min: 0, max: 20, step: 0.1, value: view.thickness, onchange: onChange((t) => (view.thickness = Math.max(0, Number(t.value) || 0))) }), h('span', { class: 'unit', text: 'A' })),
            control('Labels', h('input', { type: 'checkbox', checked: view.labels || null, onchange: onChange((t) => (view.labels = t.checked)) })),
            control('Smooth', h('input', { type: 'checkbox', checked: view.smooth || null, onchange: onChange((t) => (view.smooth = t.checked)) }))
          ),
          h('p', { id: 'map-status', class: 'small muted' })
        )
      : null;

    const spaceGroupPeaks = J.isSpaceGroupFrame(c.step.frame);
    const panel3d = h(
      'figure',
      { class: 'panel viewer' },
      h('figcaption', {}, h('span', { class: 'viewer-title', text: '3D' }), h('span', { class: 'muted small', text: 'drag to rotate · wheel to zoom · double-click to reset' })),
      h('div', { class: 'canvas-box' }, h('canvas', { id: 'view3d-canvas', 'aria-label': '3D view of the cell' })),
      h(
        'div',
        { class: 'controls' },
        hasMap
          ? control('Map', h('input', { type: 'checkbox', checked: view.showMap || null, onchange: onChange((t) => (view.showMap = t.checked)) }))
          : null,
        hasMap
          ? control('above', h('input', { type: 'number', min: 0.5, max: 100, step: 0.5, value: view.threshold, onchange: onChange((t) => (view.threshold = Math.max(0.5, Number(t.value) || 3))) }), h('span', { class: 'unit', text: 'rms' }))
          : null,
        control('Labels', h('input', { type: 'checkbox', checked: view.labels3d || null, onchange: onChange((t) => (view.labels3d = t.checked)) })),
        spaceGroupPeaks && state.symops.length > 1
          ? control('Symmetry copies', h('input', { type: 'checkbox', checked: view.copies || null, onchange: onChange((t) => (view.copies = t.checked)) }))
          : null,
        h(
          'span',
          { class: 'button-group' },
          ['a', 'b', 'c'].map((axis) => h('button', { class: 'small-button', title: `View along ${axis}`, onclick: () => view3d.viewAlong(axis), text: `along ${axis}` }))
        )
      ),
      h('p', { id: 'cloud-status', class: 'small muted' })
    );

    const frameToggle = c.canMove
      ? h(
          'div',
          { class: 'frame-toggle' },
          h(
            'label',
            {},
            h('input', {
              type: 'checkbox',
              checked: view.spaceGroupFrame || null,
              onchange: (event) => {
                view.spaceGroupFrame = event.target.checked;
                view.indexLocked = false;
                renderStep(state.index);
              },
            }),
            ` Show in the space-group frame (x' = ${state.transform.sign < 0 ? '-' : ''}x + t, t = ${vector(state.transform.shift)}, from step ${state.transform.step})`
          )
        )
      : null;

    const backgroundNote =
      c.background && c.background.step !== c.step
        ? h(
            'p',
            { class: 'small muted background-note' },
            `This step has no map of its own: the peaks are drawn on the map of step ${c.background.step.step} (${c.background.step.title})` +
              (c.background.transform
                ? c.step.frame === 'space group (standard origin)'
                  ? ', moved to the standard origin.'
                  : ', moved into the space-group frame.'
                : '.')
          )
        : null;

    fill(box, frameToggle, backgroundNote, h('div', { class: 'viewer-row' }, sectionPanel, panel3d));
    slice = sectionPanel ? new J.SliceView($('#slice-canvas'), tooltip) : null;
    view3d = new J.View3D($('#view3d-canvas'), tooltip);
    observeResize();
  }

  function colourScale(map) {
    const signedMap = map.min < -0.1 * map.max;
    const kind = view.colormap === 'auto' ? (signedMap ? 'diverging' : 'sequential') : view.colormap;
    const top = view.clip * map.rms;
    const dark = document.documentElement.dataset.theme === 'dark';
    return kind === 'diverging' ? J.colorScale(kind, -top, top, dark) : J.colorScale(kind, 0, top, dark);
  }

  function symmetryCopies(peaks, molecule) {
    const out = [];
    for (const { op } of state.symops.slice(1)) {
      let moved = peaks.map((p) => J.applySymop(op, p.f));
      if (molecule) {
        // keep the molecule whole; put its centre in the cell
        const centre = [0, 1, 2].map((a) => moved.reduce((s, f) => s + f[a], 0) / moved.length);
        const shift = centre.map((x) => -Math.floor(x));
        moved = moved.map((f) => f.map((x, a) => x + shift[a]));
      } else {
        moved = moved.map((f) => f.map((x) => x - Math.floor(x)));
      }
      moved.forEach((f, i) => out.push(Object.assign({}, peaks[i], { f, copy: true })));
    }
    return out;
  }

  function updateViews() {
    const c = current;
    if (!c || !$('#viewers')) return;
    const map = c.map;
    const step = c.step;
    const patterson = step.frame && step.frame.startsWith('Patterson');
    const axisNames = patterson ? ['u', 'v', 'w'] : ['x', 'y', 'z'];
    const scale = map ? colourScale(map) : null;
    if (slice && map) {
      const k = { x: 0, y: 1, z: 2 }[view.plane];
      const n = map.size[k];
      view.index = J.wrapGrid(view.index, n);
      const input = $('#index');
      input.max = String(n - 1);
      input.value = String(view.index);
      const f = (view.index + map.start[k]) / map.sampling[k];
      $('#section-readout').textContent = `${axisNames[k]} = ${f.toFixed(3)} (${view.index}/${n}) · ${J.planeSpacing(state.manifest.cell, k).toFixed(2)} A cell height`;
      slice.set({
        map,
        cell: state.manifest.cell,
        peaks: c.peaks,
        plane: view.plane,
        index: view.index,
        scale,
        contours: view.contours,
        contourStep: view.contourSigma * map.rms,
        signed: scale.signed,
        thickness: view.thickness,
        smooth: view.smooth,
        labels: view.labels,
        axisNames,
      });
      $('#legend-bar').style.background = J.scaleGradient(scale);
      $('#legend-lo').textContent = fmt(scale.lo);
      $('#legend-hi').textContent = `${fmt(scale.hi)} (${view.clip} rms)`;
      const status = $('#map-status');
      if (!status.classList.contains('error')) {
        status.textContent = `Grid ${map.size.join(' x ')} · min ${fmt(map.min)} · max ${fmt(map.max)} · rms ${fmt(map.rms)} · ${c.mapStep.map}`;
      }
    }
    let atoms = c.peaks;
    const molecule = step.name === 'structure';
    if (view.copies && J.isSpaceGroupFrame(step.frame) && state.symops.length > 1) {
      atoms = atoms.concat(symmetryCopies(c.peaks, molecule));
    }
    const links = molecule
      ? ((step.extra || {}).links || []).map((l) => [l[0] - 1, l[1] - 1])
      : [];
    view3d.set({
      cell: state.manifest.cell,
      map,
      showMap: view.showMap && Boolean(map),
      threshold: map ? view.threshold * map.rms : 0,
      scale,
      atoms,
      bonds: !patterson,
      links,
      showLabels: view.labels3d,
      centre: molecule ? 'atoms' : 'cell',
    });
    const cloud = $('#cloud-status');
    if (cloud) {
      cloud.textContent = map && view.showMap
        ? `${view3d.points.length} grid points above ${view.threshold} rms${view3d.truncated ? ' (the strongest 30000 shown)' : ''}` +
          (c.peaks.length ? ` · ${c.peaks.length} peaks` : '')
        : `${c.peaks.length} peaks`;
    }
  }

  let resizeObserver = null;
  function observeResize() {
    if (resizeObserver) resizeObserver.disconnect();
    if (!window.ResizeObserver) return;
    resizeObserver = new ResizeObserver(() => {
      if (slice && slice.state) slice.draw();
      if (view3d) view3d.request();
    });
    for (const id of ['#slice-canvas', '#view3d-canvas']) {
      const el = $(id);
      if (el) resizeObserver.observe(el);
    }
  }

  /* ------------------------------------------------------------------ */
  /* Folder picking and dropping                                        */
  /* ------------------------------------------------------------------ */

  function readEntry(entry, path, out) {
    return new Promise((resolve) => {
      if (entry.isFile) {
        entry.file(
          (file) => {
            out.push({ file, path: path + file.name });
            resolve();
          },
          () => resolve()
        );
      } else if (entry.isDirectory) {
        const reader = entry.createReader();
        const all = [];
        const next = () =>
          reader.readEntries(
            async (batch) => {
              if (batch.length === 0) {
                for (const e of all) await readEntry(e, `${path}${entry.name}/`, out);
                resolve();
              } else {
                all.push(...batch);
                next();
              }
            },
            () => resolve()
          );
        next();
      } else {
        resolve();
      }
    });
  }

  async function filesFromDrop(event) {
    const items = Array.from(event.dataTransfer.items || []);
    const out = [];
    const entries = items.map((i) => (i.webkitGetAsEntry ? i.webkitGetAsEntry() : null)).filter(Boolean);
    if (entries.length) {
      for (const e of entries) await readEntry(e, '', out);
    } else {
      for (const file of Array.from(event.dataTransfer.files || [])) out.push({ file, path: file.name });
    }
    return out;
  }

  /* ------------------------------------------------------------------ */
  /* Theme and start-up                                                 */
  /* ------------------------------------------------------------------ */

  function applyTheme(theme) {
    document.documentElement.dataset.theme = theme;
    $('#theme').textContent = theme === 'dark' ? 'Light theme' : 'Dark theme';
    try {
      localStorage.setItem('jardin-theme', theme);
    } catch (error) {
      /* storage may be unavailable on file:// */
    }
    if (current) updateViews();
  }

  function start() {
    tooltip.el = $('#tooltip');
    const params = new URLSearchParams(location.search);
    let theme = ['light', 'dark'].includes(params.get('theme')) ? params.get('theme') : null;
    try {
      theme = theme || localStorage.getItem('jardin-theme');
    } catch (error) {
      /* storage may be unavailable on file:// */
    }
    if (!theme) theme = window.matchMedia && window.matchMedia('(prefers-color-scheme: dark)').matches ? 'dark' : 'light';
    applyTheme(theme);
    $('#theme').addEventListener('click', () => applyTheme(document.documentElement.dataset.theme === 'dark' ? 'light' : 'dark'));

    const pick = (input) =>
      input.addEventListener('change', () => {
        const files = Array.from(input.files || []).map((file) => ({ file, path: file.webkitRelativePath || file.name }));
        input.value = '';
        if (files.length) loadSafely(() => J.sourceFromFiles(files));
      });
    pick($('#folder-input'));
    pick($('#files-input'));

    let depth = 0;
    document.addEventListener('dragenter', (e) => {
      e.preventDefault();
      depth += 1;
      document.body.classList.add('dragging');
    });
    document.addEventListener('dragleave', () => {
      depth = Math.max(0, depth - 1);
      if (depth === 0) document.body.classList.remove('dragging');
    });
    document.addEventListener('dragover', (e) => e.preventDefault());
    document.addEventListener('drop', async (e) => {
      e.preventDefault();
      depth = 0;
      document.body.classList.remove('dragging');
      const files = await filesFromDrop(e);
      if (files.length) loadSafely(() => J.sourceFromFiles(files));
    });

    $('#prev').addEventListener('click', () => state && selectStep(Math.max(0, state.index - 1)));
    $('#next').addEventListener('click', () => state && selectStep(state.index + 1));
    document.addEventListener('keydown', (e) => {
      if (!state || e.altKey || e.ctrlKey || e.metaKey) return;
      const tag = (e.target.tagName || '').toLowerCase();
      if (tag === 'input' || tag === 'select' || tag === 'textarea') return;
      if (e.key === 'ArrowRight') selectStep(state.index < 0 ? 0 : state.index + 1);
      else if (e.key === 'ArrowLeft') selectStep(Math.max(0, state.index - 1));
      else if ((e.key === 'PageUp' || e.key === 'PageDown') && current && current.map) {
        e.preventDefault();
        view.index += e.key === 'PageUp' ? 1 : -1;
        view.indexLocked = true;
        updateViews();
      }
    });

    const url = params.get('steps');
    if (url) loadSafely(() => J.sourceFromUrl(url));
  }

  // for tests (gui/tests/test.html)
  J.app = { load: (source) => load(source), selectStep: (i) => selectStep(i), selectTab: (id) => selectTab(id), state: () => state, current: () => current, view };

  document.addEventListener('DOMContentLoaded', start);
})();
