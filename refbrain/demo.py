"""Static, offline HTML demo of the v0.1 reference brain."""
from __future__ import annotations

import json
import math
import time
from pathlib import Path

from . import store

DEFAULT_REGION = "SSp"
DERIVED = Path(__file__).resolve().parents[1] / "data" / "derived"


def _subtree_ids(con, structure_id: str) -> set[str]:
    out, stack = set(), [structure_id]
    while stack:
        cur = stack.pop()
        out.add(cur)
        stack.extend(r["structure_id"] for r in con.execute(
            "SELECT structure_id FROM structures WHERE parent_id=?", (cur,)))
    return out


def build_payload(con, region: str = DEFAULT_REGION, top_n: int = 12) -> dict:
    profile = store.region_profile(con, region)
    sid = profile["structure"]["structure_id"]
    subtree = _subtree_ids(con, sid)
    ancestors = {a["structure_id"] for a in store.ancestors(con, sid)[1:]}
    projections = [p for p in store.projections_from(con, region, limit=400)
                   if p["structure_id"] not in subtree and p["structure_id"] not in ancestors
                   and p["has_voxels"]][:top_n]
    network = store.vessel_network_for(con, sid)
    geometry, details = None, {}
    flows, flow_values = {}, {}
    if network:
        geometry = store.vessel_geometry(con, network["network_id"])
        order = [s["id"] for s in geometry["segments"]]
        neighbours, seg_rows, coords = {}, {}, {}
        for r in con.execute("SELECT node_id, x_um, y_um, z_um, degree FROM vessel_nodes"):
            coords[r["node_id"]] = (r["x_um"], r["y_um"], r["z_um"], r["degree"])
        for r in con.execute("SELECT segment_id, node_a, node_b, diameter_um, length_um FROM vessels"):
            neighbours.setdefault(r["node_a"], []).append(r["segment_id"])
            neighbours.setdefault(r["node_b"], []).append(r["segment_id"])
            seg_rows[r["segment_id"]] = (r["node_a"], r["node_b"], r["diameter_um"], r["length_um"])
        evidence = {}
        for r in con.execute("SELECT entity_id, evidence_id, status, source_name FROM evidence "
                             "WHERE entity_kind LIKE 'vessel_segment%' ORDER BY status"):
            evidence.setdefault(r["entity_id"], []).append(dict(r))
        for seg_id, (na, nb, diam, length) in seg_rows.items():
            details[seg_id] = {
                "diameter_um": diam, "radius_um": diam / 2.0, "length_um": length,
                "surface_area_um2": math.pi * diam * length,
                "nodes": [{"node_id": n, "xyz_um": coords[n][:3], "degree": coords[n][3]} for n in (na, nb)],
                "adjacent_segments": sorted({s for n in (na, nb) for s in neighbours.get(n, []) if s != seg_id}),
                "evidence": evidence.get(seg_id, []),
            }
        for run in store.flow_runs(con):
            if run["network_id"] != network["network_id"]:
                continue
            rows = {r["segment_id"]: float(r["flow_nl_min"]) for r in con.execute(
                "SELECT segment_id, flow_nl_min FROM flow_results WHERE run_id=?", (run["run_id"],))}
            if not rows:
                continue
            flows[run["run_id"]] = {
                "label": f'{run["bc_set"]}: {run["title"]}',
                "inlet_pressure_mmhg": run["inlet_pressure_mmhg"],
                "outlet_pressure_surface_mmhg": run["outlet_pressure_surface_mmhg"],
                "outlet_pressure_deep_mmhg": run["outlet_pressure_deep_mmhg"],
                "hematocrit": run["hematocrit"],
                "n_inlets": run["n_inlets"], "n_outlets": run["n_outlets"],
                "max_residual_nl_min": run["max_residual_nl_min"],
                "total_inflow_nl_min": run["total_inflow_nl_min"],
                "model": run["model"], "solver": run["solver"], "status": "simulated",
            }
            flow_values[run["run_id"]] = [
                (rows[s] if s in rows else None) for s in order]

    reg = con.execute("SELECT * FROM registration").fetchone()
    datasets = [dict(r) for r in con.execute(
        "SELECT dataset_id, name, license, license_url, sha256, bytes, species FROM datasets")]
    from . import wholebrain
    brain = wholebrain.build_payload(con, DERIVED, slices_per_plane=12)
    return {
        "region": profile["structure"],
        "coverage": profile["coverage"],
        "children": profile["children"],
        "projections": projections,
        "network": network,
        "geometry": geometry,
        "details": details,
        "flows": flows,
        "flow_values": flow_values,
        "brain": brain,
        "registration": dict(reg) if reg else None,
        "datasets": datasets,
        "gaps": store.missing_fields(con, sid),
        "evidence_counts": {r["entity_kind"]: r["n"] for r in con.execute(
            "SELECT entity_kind, COUNT(*) n FROM evidence GROUP BY entity_kind")},
    }


_TEMPLATE = """<!doctype html>
<html lang="zh"><head><meta charset="utf-8">
<title>Reference brain - __ACRONYM__ (structure + simulated flow)</title>
<style>
 body { font: 14px/1.45 system-ui, "Segoe UI", sans-serif; margin: 0; color: #1b1b1b; background: #fafafa; }
 header { background: #12263a; color: #fff; padding: 18px 28px; }
 header h1 { margin: 0 0 4px; font-size: 20px; }
 header .sub { color: #b9c6d4; font-size: 13px; }
 main { display: grid; grid-template-columns: minmax(430px, 1fr) 500px; gap: 22px; padding: 22px 28px 60px; }
 section { background: #fff; border: 1px solid #dfe3e8; border-radius: 8px; padding: 16px 18px; margin-bottom: 18px; }
 h2 { font-size: 14px; margin: 0 0 10px; letter-spacing: .03em; color: #4a5568; }
 table { border-collapse: collapse; width: 100%; font-size: 13px; }
 th, td { text-align: left; padding: 4px 6px; border-bottom: 1px solid #eef1f4; vertical-align: top; }
 .muted { color: #6b7280; }
 .pill { display: inline-block; padding: 1px 8px; border-radius: 10px; font-size: 12px; white-space: nowrap; }
 .ok { background: #dcfce7; color: #14532d; }
 .gap { background: #fee2e2; color: #7f1d1d; }
 .atlas { background: #e0e7ff; color: #1e3a8a; }
 svg { width: 100%; height: auto; background: #0d1b2a; border-radius: 6px; display: block; margin-bottom: 4px; }
 svg path { cursor: pointer; }
 svg path:hover { stroke: #ffd166 !important; }
 #detail td:first-child { width: 165px; color: #4b5563; }
 code { background: #f1f5f9; padding: 1px 4px; border-radius: 3px; word-break: break-all; }
 .note { font-size: 12px; color: #6b7280; }
 label.toggle { user-select: none; cursor: pointer; font-weight: 600; display: block; margin-bottom: 8px; }
 .nav3d { display: flex; flex-wrap: wrap; align-items: center; gap: 14px; padding: 10px 28px;
   background: #eef2f7; border-bottom: 1px solid #dfe3e8; font-size: 13px; }
 .nav3d a { color: #12263a; text-decoration: none; border-bottom: 1px solid #9fb3c8; }
 .nav3d a:hover { border-bottom-color: #12263a; }
</style></head>
<body>
<header>
  <h1>Reference brain - __NAME__ (<code>__ACRONYM__</code>)</h1>
  <div class="sub">Adult mouse | Allen CCF 2017 | __VOLUME__ mm3 | structure <code>__SID__</code> | v0.1 structure + v0.2 steady flow | built __BUILD__</div>
</header>
<nav class="nav3d">
  <b>3D 视图 / 3D views</b>
  <a href="brain3d.html">① 全脑结构 3D 骨架（点选脑区，Allen CCF 2017，50 µm）</a>
  <a href="vessels3d.html">② 推断脑血管骨架（116 个脑区，measured/inferred 已分级）</a>
  <a href="whole_brain_montage.png">③ 全脑三视图 PNG</a>
  <span class="muted">全部离线自包含 HTML，无需网络、无需 API key</span>
</nav>
<main>
<div>
  <section>
    <h2>0. Whole-brain structural atlas (Allen CCF 2017, all __NSTRUCT__ structures)</h2>
    <p class="note" style="margin:0 0 8px">
      <label>plane:
        <select id="wbplane">
          <option value="coronal">coronal (AP series)</option>
          <option value="sagittal">sagittal (ML series)</option>
          <option value="horizontal">horizontal (DV series)</option>
        </select>
      </label>
      <label style="margin-left:10px">slice:
        <input type="range" id="wbslice" min="0" max="11" value="6" style="width:150px;vertical-align:middle">
      </label>
      <span id="wbpos" class="muted"></span>
    </p>
    <canvas id="wbslicecanvas" width="684" height="480" style="width:100%;height:auto;background:#121820;border-radius:6px;image-rendering:pixelated;display:block"></canvas>
    <p class="note" id="wbaxes"></p>
    <p class="note">Cyan tint/outline = SSp (24.3 mm³ of ~470 mm³ annotated brain). <b>Hover</b> a pixel for its structure, <b>click</b> to pin it. Voxel size 100 µm (down-sampled 10× from the 10 µm CCF volume for interactivity).</p>
    <p class="note"><b>Scope:</b> the atlas is whole-brain (1332 x 800 x 1140 voxels = 13.2 x 8.0 x 11.4 mm). The <b>measured</b> vasculature is local only (one 610 x 610 x 660 µm block in SSp), so it cannot be overlaid on these slices. A separate page carries the <a href="vessels3d.html">inferred whole-brain vascular scaffold</a> (116 regions, every record tagged inferred/assumed), and <a href="brain3d.html">a 3D structural skeleton</a> built from the same annotation volume.</p>
    <table id="wbpin"><tbody><tr><td colspan="2" class="muted">no structure pinned</td></tr></tbody></table>
  </section>
  <section>
    <h2>1. Non-vascular question (still answerable with the vessel layer off)</h2>
    <p class="note">Q: which regions <b>outside __ACRONYM__</b> receive the strongest projections from __ACRONYM__ injections? This panel reads only the Allen connectivity table, never the vessel tables.</p>
    <table><thead><tr><th>target</th><th>name</th><th>projection_density</th><th>experiments</th><th>evidence ID</th></tr></thead>
      <tbody>__PROJ_ROWS__</tbody></table>
  </section>
  <section>
    <h2>Coverage (gaps are explicit; missing is not zero)</h2>
    <table><thead><tr><th>modality</th><th>status</th><th>detail</th></tr></thead><tbody>__COVERAGE_ROWS__</tbody></table>
  </section>
  <section>
    <h2>Structure hierarchy</h2>
    <table><thead><tr><th>child</th><th>volume (mm3)</th></tr></thead><tbody>__CHILD_ROWS__</tbody></table>
  </section>
</div>
<div>
  <section>
    <h2>2. Vessel layer (local geometry; not CCF coordinates)</h2>
    <label class="toggle"><input type="checkbox" id="vasc" checked> show vessel network</label>
    <p class="note" style="margin:0 0 8px">
      <label>view:
        <select id="view">__VIEW_OPTIONS__</select>
      </label>
      <span id="legend" class="muted"></span>
    </p>
    <div id="plot">
      <svg id="svgxy" viewBox="0 0 620 620"></svg>
      <div class="note">XY projection (block surface at top); line width = diameter</div>
      <svg id="svgxz" viewBox="0 0 620 300"></svg>
      <div class="note">XZ projection (depth 0-660 um)</div>
    </div>
    <p id="runparams" class="note"></p>
    <p class="note">__REGISTRATION__</p>
    <table id="detail"><tbody><tr><td colspan="2" class="muted">Click any vessel segment to see its geometry, units, adjacent nodes and sources.</td></tr></tbody></table>
  </section>
  <section>
    <h2>Data sources and licenses</h2>
    <table><tbody>__DATASET_ROWS__</tbody></table>
  </section>
</div>
</main>
<script>
const DATA = __PAYLOAD__;
const NS = 'http://www.w3.org/2000/svg';
const el = id => document.getElementById(id);
const bb = DATA.geometry ? DATA.geometry.bbox_um : {x:[0,1], y:[0,1], z:[0,1]};
const W = 620, H = 620, W2 = 620, H2 = 300;
const sc = (v, lo, hi, size) => size * (v - lo) / Math.max(1e-6, hi - lo);
const SEGS = DATA.geometry ? DATA.geometry.segments : [];
const INDEX = {};
SEGS.forEach((s, i) => { INDEX[s.id] = i; });
const PATHS = [];   // [xyPath, xzPath] per segment, in SEGS order
function diamColour(d) { return d > 12 ? '#f4a261' : (d > 6 ? '#8ecae6' : '#5c8a9e'); }
function flowColour(q, scale) {
  if (q === null || q === undefined) return '#2b3a4a';
  const t = Math.log1p(Math.abs(q)) / Math.log1p(scale);
  if (q >= 0) {  // flow along node_a -> node_b: warm ramp
    const c = Math.round(90 + 145 * Math.min(1, t));
    return `rgb(${c},${Math.round(40 + 120 * t)},${Math.round(30 + 20 * t)})`;
  }
  const c = Math.round(90 + 145 * Math.min(1, t));           // opposite direction: cool ramp
  return `rgb(${Math.round(20 + 30 * t)},${Math.round(90 + 100 * t)},${c})`;
}
if (DATA.geometry) {
  const x0 = bb.x[0], x1 = bb.x[1], y0 = bb.y[0], y1 = bb.y[1], z0 = bb.z[0], z1 = bb.z[1];
  for (const s of SEGS) {
    const w = Math.max(0.4, s.d / 3.2);
    const p1 = document.createElementNS(NS, 'path');
    p1.setAttribute('d', 'M ' + sc(s.a[0],x0,x1,W) + ' ' + (H-sc(s.a[1],y0,y1,H)) + ' L ' + sc(s.b[0],x0,x1,W) + ' ' + (H-sc(s.b[1],y0,y1,H)));
    p1.setAttribute('stroke', diamColour(s.d)); p1.setAttribute('stroke-width', w); p1.setAttribute('data-id', s.id);
    el('svgxy').appendChild(p1);
    const p2 = document.createElementNS(NS, 'path');
    p2.setAttribute('d', 'M ' + sc(s.a[0],x0,x1,W2) + ' ' + sc(s.a[2],z0,z1,H2) + ' L ' + sc(s.b[0],x0,x1,W2) + ' ' + sc(s.b[2],z0,z1,H2));
    p2.setAttribute('stroke', diamColour(s.d)); p2.setAttribute('stroke-width', w); p2.setAttribute('data-id', s.id);
    el('svgxz').appendChild(p2);
    PATHS.push([p1, p2, s]);
  }
}
function paint(view) {
  const flow = DATA.flow_values && DATA.flow_values[view];
  let scale = 1;
  if (flow) { scale = Math.max(1e-9, ...flow.filter(v => v !== null).map(v => Math.abs(v))); }
  for (const [p1, p2, s] of PATHS) {
    let colour;
    if (!flow) { colour = diamColour(s.d); }
    else { colour = flowColour(flow[INDEX[s.id]], scale); }
    p1.setAttribute('stroke', colour);
    p2.setAttribute('stroke', colour);
  }
  const meta = DATA.flows && DATA.flows[view];
  el('legend').textContent = flow
    ? 'warm = flow along node_a->node_b, cool = reversed; brightness ~ log|Q|; max |Q| = ' + scale.toFixed(1) + ' nl/min'
    : 'colour by diameter (orange >12 um, light blue 6-12 um, dark blue <6 um)';
  el('runparams').innerHTML = meta
    ? 'run <code>' + view + '</code> | ' + meta.model + '<br>'
      + 'inlets ' + meta.n_inlets + ' @ ' + meta.inlet_pressure_mmhg + ' mmHg; outlets ' + meta.n_outlets
      + ' @ ' + meta.outlet_pressure_surface_mmhg + '/' + meta.outlet_pressure_deep_mmhg + ' mmHg (superficial/deep); '
      + 'HD ' + meta.hematocrit + '; total inflow ' + meta.total_inflow_nl_min.toFixed(2) + ' nl/min; '
      + 'max |node balance residual| ' + meta.max_residual_nl_min.toExponential(2) + ' nl/min; status <b>' + meta.status + '</b>'
    : 'geometry only: no flow field displayed';
}
paint('structure');
el('view').addEventListener('change', e => { paint(e.target.value); renderDetail(lastId); });
const row = (k, v) => '<tr><td>' + k + '</td><td>' + v + '</td></tr>';

// ---------------------------------------------------------------- whole brain
const B = DATA.brain;
(function initWholeBrain() {
  if (!B || !B.planes) { return; }
  const cv = el('wbslicecanvas');
  const ctx = cv.getContext('2d');
  const ids = B.label_ids;
  const n = ids.length;
  const col = new Uint8ClampedArray(n * 3);
  const bg = [18, 24, 32];
  col[0] = bg[0]; col[1] = bg[1]; col[2] = bg[2];
  for (let i = 1; i < n; i++) {
    const meta = B.labels[String(ids[i])];
    if (meta) {
      col[i * 3] = meta.color[0]; col[i * 3 + 1] = meta.color[1]; col[i * 3 + 2] = meta.color[2];
    } else {
      col[i * 3] = 60; col[i * 3 + 1] = 60; col[i * 3 + 2] = 60;
    }
  }
  const sspIdx = new Set((B.ssp_label_ids || []).map(id => ids.indexOf(id)).filter(i => i > 0));
  let cur = null, arr = null, pinned = null;

  function b64ToU16(b64) {
    const bin = atob(b64);
    const bytes = new Uint8Array(bin.length);
    for (let i = 0; i < bin.length; i++) bytes[i] = bin.charCodeAt(i);
    return new Uint16Array(bytes.buffer);
  }

  function decode(i) {
    const s = B.planes[el('wbplane').value][i];
    if (!s) return null;
    cur = s; arr = b64ToU16(s.labels);
    cv.width = s.w; cv.height = s.h;
    const img = ctx.createImageData(s.w, s.h);
    for (let p = 0; p < arr.length; p++) {
      const k = arr[p];
      img.data[p * 4] = col[k * 3];
      img.data[p * 4 + 1] = col[k * 3 + 1];
      img.data[p * 4 + 2] = col[k * 3 + 2];
      img.data[p * 4 + 3] = 255;
    }
    // SSp: tint + outline
    const w = s.w;
    for (let p = 0; p < arr.length; p++) {
      if (!sspIdx.has(arr[p])) continue;
      img.data[p * 4] = (img.data[p * 4] * 0.45 + 0 * 0.55) | 0;
      img.data[p * 4 + 1] = (img.data[p * 4 + 1] * 0.45 + 235 * 0.55) | 0;
      img.data[p * 4 + 2] = (img.data[p * 4 + 2] * 0.45 + 235 * 0.55) | 0;
      const x = p % w, y = (p / w) | 0;
      const right = x + 1 < w ? arr[p + 1] : 0, down = y + 1 < s.h ? arr[p + w] : 0;
      if (!sspIdx.has(right) || !sspIdx.has(down)) {
        img.data[p * 4] = 0; img.data[p * 4 + 1] = 255; img.data[p * 4 + 2] = 255;
      }
    }
    ctx.putImageData(img, 0, 0);
    const pl = el('wbplane').value;
    el('wbpos').textContent = 'slice ' + i + '/' + (B.planes[pl].length - 1)
      + '  |  ' + s.extent.position_axis + ' = ' + (s.position_um / 1000).toFixed(2) + ' mm';
    el('wbaxes').textContent = 'horizontal: ' + s.extent.horizontal_axis
      + ' (' + (s.extent.horizontal_um / 1000).toFixed(1) + ' mm) | vertical: ' + s.extent.vertical_axis
      + ' (' + (s.extent.vertical_um / 1000).toFixed(1) + ' mm) | labelled area '
      + (s.labelled_fraction * 100).toFixed(0) + '%';
  }

  function hit(ev) {
    if (!arr) return null;
    const r = cv.getBoundingClientRect();
    const x = Math.floor((ev.clientX - r.left) / r.width * cv.width);
    const y = Math.floor((ev.clientY - r.top) / r.height * cv.height);
    if (x < 0 || y < 0 || x >= cv.width || y >= cv.height) return null;
    const k = arr[y * cv.width + x];
    const id = ids[k];
    return { k, id, meta: id ? B.labels[String(id)] : null,
             x, y,
             um: {h: (x * 100).toFixed(0), v: (y * 100).toFixed(0)} };
  }

  cv.addEventListener('mousemove', ev => {
    const h = hit(ev);
    if (!h || !h.meta) { cv.title = 'outside annotated brain'; return; }
    cv.title = h.meta.acronym + ' - ' + h.meta.name;
  });
  cv.addEventListener('click', ev => {
    const h = hit(ev);
    if (!h || !h.meta) {
      el('wbpin').querySelector('tbody').innerHTML = row('pinned', '<span class="muted">outside annotated brain (label 0)</span>');
      return;
    }
    pinned = h.id;
    const cov = (B.coverage[String(h.id)] || {});
    const covTxt = Object.keys(cov).sort().map(m => m + ': ' + cov[m]).join('<br>');
    el('wbpin').querySelector('tbody').innerHTML =
      row('structure', '<b>' + h.meta.acronym + '</b> - ' + h.meta.name)
      + row('allen id', '<code>' + h.id + '</code>')
      + row('volume (mm3)', h.meta.volume_mm3)
      + row('slice position (um)', cur.extent.position_axis + ' ' + (cur.position_um).toFixed(0)
            + ' ; pixel ' + h.um.h + ' / ' + h.um.v)
      + row('coverage', covTxt || '<span class="muted">no coverage row</span>')
      + row('data caveat', 'annotation label = atlas positioning only; not a measurement in this animal');
  });

  el('wbplane').addEventListener('change', () => {
    const pl = B.planes[el('wbplane').value];
    el('wbslice').max = pl.length - 1;
    el('wbslice').value = Math.floor(pl.length / 2);
    decode(parseInt(el('wbslice').value, 10));
  });
  el('wbslice').addEventListener('input', e => decode(parseInt(e.target.value, 10)));
  el('wbslice').value = Math.min(6, B.planes.coronal.length - 1);
  decode(parseInt(el('wbslice').value, 10));
})();

let lastId = null;
function renderDetail(id) {
  const d = DATA.details[id];
  if (!d) { el('detail').querySelector('tbody').innerHTML = row('not found', id); return; }
  lastId = id;
  const short = n => n.replace('RB:VND:BOAS2014-AMIRA:', 'N');
  let html = row('segment_id', '<code>' + id + '</code>')
    + row('length (um, derived)', d.length_um.toFixed(3))
    + row('diameter (um, observed)', d.diameter_um.toFixed(3))
    + row('radius (um)', d.radius_um.toFixed(3))
    + row('surface area (um2, derived)', d.surface_area_um2.toFixed(1))
    + row('node A (um, degree)', short(d.nodes[0].node_id) + ' | ' + d.nodes[0].xyz_um.map(v=>v.toFixed(1)).join(', ') + ' | deg ' + d.nodes[0].degree)
    + row('node B (um, degree)', short(d.nodes[1].node_id) + ' | ' + d.nodes[1].xyz_um.map(v=>v.toFixed(1)).join(', ') + ' | deg ' + d.nodes[1].degree)
    + row('adjacent segments (' + d.adjacent_segments.length + ')', d.adjacent_segments.slice(0, 40).map(s => s.split(':').pop()).join(', '));
  const view = el('view').value;
  const values = DATA.flow_values && DATA.flow_values[view];
  if (values) {
    const q = values[INDEX[id]];
    const dir = q >= 0 ? 'a -> b' : 'b -> a';
    const v = Math.abs(q) * 1e-3 / 60.0 / (Math.PI * Math.pow(d.diameter_um / 2000.0, 2));
    html += row('flow Q (nl/min, simulated)', q.toFixed(4))
         + row('direction', dir + (q >= 0 ? ' (along geometry)' : ' (against geometry)'))
         + row('mean velocity (mm/s, derived)', v.toFixed(4))
         + row('run', '<code>' + view + '</code>');
  } else {
    html += row('flow', '<span class="muted">not shown in this view; pick a flow run above</span>');
  }
  html += row('evidence chain', d.evidence.map(e => '<code>' + e.evidence_id + '</code> ' + e.status + ' | ' + e.source_name).join('<br>'));
  el('detail').querySelector('tbody').innerHTML = html;
}
document.addEventListener('click', e => {
  const id = e.target && e.target.getAttribute && e.target.getAttribute('data-id');
  if (id) renderDetail(id);
});
el('vasc').addEventListener('change', e => { el('plot').style.display = e.target.checked ? '' : 'none'; });
</script>
</body></html>"""


def _fmt_rows(rows):
    return "\n".join("<tr>" + "".join(f"<td>{c}</td>" for c in row) + "</tr>" for row in rows)


def write_demo(con, out_path, region: str = DEFAULT_REGION) -> Path:
    p = build_payload(con, region)
    st = p["region"]
    status_class = {"data_backed": "ok", "atlas_only": "atlas", "not_covered": "gap", "assumed": "gap"}
    coverage_rows = _fmt_rows(
        [(m, f'<span class="pill {status_class.get(v["status"], "atlas")}">{v["status"]}</span>', v["detail"])
         for m, v in sorted(p["coverage"].items())])
    proj_rows = _fmt_rows(
        [(x["acronym"], x["name"], f'{x["projection_density"]:.4f}', x["n_datasets"],
          f'<code>{x["evidence_id"]}</code>') for x in p["projections"]]) \
        or '<tr><td colspan="5" class="muted">no data</td></tr>'
    child_rows = _fmt_rows(
        [(c["acronym"], f'{(c["volume_um3"] or 0)/1e9:.3f}') for c in p["children"] if (c["volume_um3"] or 0) > 0]) \
        or '<tr><td colspan="2" class="muted">none</td></tr>'
    dataset_rows = _fmt_rows(
        [(d["name"], f'{d["license"]}<br><span class="note">{d["bytes"]/1e6:.1f} MB | sha256 {d["sha256"][:12]}... | {d["species"]}</span>')
         for d in p["datasets"]])
    payload = {"geometry": p["geometry"], "details": p["details"],
               "flows": p["flows"], "flow_values": p["flow_values"], "brain": p["brain"]}
    view_options = '<option value="structure">structure (diameter)</option>' + "".join(
        f'<option value="{rid}">flow · {meta["label"]}</option>' for rid, meta in p["flows"].items())
    html = (_TEMPLATE
            .replace("__ACRONYM__", st["acronym"]).replace("__NAME__", st["name"])
            .replace("__VOLUME__", f'{st["volume_um3"]/1e9:.2f}')
            .replace("__SID__", st["structure_id"])
            .replace("__NSTRUCT__", str(p["brain"]["n_structures"]))
            .replace("__BUILD__", time.strftime("%Y-%m-%d %H:%M"))
            .replace("__PROJ_ROWS__", proj_rows)
            .replace("__COVERAGE_ROWS__", coverage_rows)
            .replace("__CHILD_ROWS__", child_rows)
            .replace("__DATASET_ROWS__", dataset_rows)
            .replace("__VIEW_OPTIONS__", view_options)
            .replace("__REGISTRATION__", (p["registration"] or {}).get("note", "no registration record"))
            .replace("__PAYLOAD__", json.dumps(payload)))
    out_path = Path(out_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(html, encoding="utf-8", newline="\n")
    return out_path
