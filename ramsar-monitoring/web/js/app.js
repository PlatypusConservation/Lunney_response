/* Global Ramsar Wetland Condition Monitor — front-end.
   Loads data/sites.json (built by ../pipeline/build_dataset.py), draws an
   interactive map and a filterable, rankable condition dashboard. No build
   step and no framework: plain ES modules-free JS + Leaflet. */

const STATUS_COLOR = { Good: "#1a9e8f", Fair: "#e0a83b", Poor: "#e0703b", Critical: "#c8443a" };
const SUBSCORE_LABELS = {
  water: "Surface water",
  veg: "Vegetation (NDVI)",
  water_bal: "Water balance",
  thermal: "Thermal stress",
};
const IND_META = {
  surface_water_extent: { label: "Surface water", unit: "km²", color: "#2b7fb3", fmt: (v) => fmtNum(v) },
  ndvi: { label: "Vegetation (NDVI)", unit: "", color: "#3a9d5d", fmt: (v) => v.toFixed(2) },
  precipitation: { label: "Rainfall", unit: "mm/yr", color: "#5b6ee0", fmt: (v) => fmtNum(v) },
  lst_anomaly: { label: "Temp. anomaly", unit: "°C", color: "#c85a3a", fmt: (v) => (v >= 0 ? "+" : "") + v.toFixed(1) },
};
const TREND_GLYPH = { Improving: "▲", Declining: "▼", Stable: "▬" };

let DATA = null;
let markers = {};
let map, markerLayer;
let selected = null;

function fmtNum(v) {
  if (v >= 1e6) return (v / 1e6).toFixed(1) + "M";
  if (v >= 1e3) return (v / 1e3).toFixed(v >= 1e4 ? 0 : 1) + "k";
  return Math.round(v).toLocaleString();
}
function el(id) { return document.getElementById(id); }

/* ---------------- init ---------------- */
async function init() {
  const res = await fetch("data/sites.json");
  DATA = await res.json();

  buildMap();
  buildChips();
  populateFilters();
  bindControls();
  render();
}

function buildMap() {
  if (typeof L === "undefined") {  // Leaflet unavailable — run list-only
    el("map").innerHTML =
      '<div style="display:grid;place-items:center;height:100%;color:#6a7b85;' +
      'font:14px system-ui;text-align:center;padding:24px">Map library unavailable.' +
      '<br>The condition dashboard on the left is fully functional.</div>';
    return;
  }
  map = L.map("map", { worldCopyJump: true, minZoom: 2 }).setView([18, 15], 2);
  L.tileLayer("https://{s}.basemaps.cartocdn.com/light_all/{z}/{x}/{y}{r}.png", {
    attribution:
      '&copy; <a href="https://www.openstreetmap.org/copyright">OpenStreetMap</a> &copy; <a href="https://carto.com/attributions">CARTO</a>',
    subdomains: "abcd",
    maxZoom: 19,
  }).addTo(map);
  markerLayer = L.layerGroup().addTo(map);
}

function buildChips() {
  const m = DATA.meta;
  const c = m.status_counts;
  const order = ["Good", "Fair", "Poor", "Critical"];
  const parts = [`<div class="chip"><b>${m.n_sites}</b> Ramsar sites</div>`];
  order.forEach((s) => {
    if (c[s]) parts.push(
      `<div class="chip"><span class="dot" style="background:${STATUS_COLOR[s]}"></span><b>${c[s]}</b> ${s}</div>`
    );
  });
  parts.push(`<div class="chip">${m.year_range[0]}–${m.year_range[1]}</div>`);
  el("chips").innerHTML = parts.join("");
}

function populateFilters() {
  const regions = [...new Set(DATA.sites.map((s) => s.region))].sort();
  const types = [...new Set(DATA.sites.map((s) => s.wetland_type))].sort();
  regions.forEach((r) => el("f-region").insertAdjacentHTML("beforeend", `<option>${r}</option>`));
  types.forEach((t) => el("f-type").insertAdjacentHTML("beforeend", `<option>${t}</option>`));
}

function bindControls() {
  ["search", "f-region", "f-status", "f-trend", "f-type", "sort"].forEach((id) =>
    el(id).addEventListener("input", render)
  );
  el("back").addEventListener("click", closeDetail);
  el("about-link").addEventListener("click", (e) => { e.preventDefault(); openAbout(); });
}

/* ---------------- filtering + rendering ---------------- */
function currentFilters() {
  return {
    q: el("search").value.trim().toLowerCase(),
    region: el("f-region").value,
    status: el("f-status").value,
    trend: el("f-trend").value,
    type: el("f-type").value,
    sort: el("sort").value,
  };
}

function applyFilters() {
  const f = currentFilters();
  let rows = DATA.sites.filter((s) => {
    if (f.region && s.region !== f.region) return false;
    if (f.status && s.status !== f.status) return false;
    if (f.trend && s.trend !== f.trend) return false;
    if (f.type && s.wetland_type !== f.type) return false;
    if (f.q && !(`${s.name} ${s.country}`.toLowerCase().includes(f.q))) return false;
    return true;
  });
  const trendRank = { Declining: 0, Stable: 1, Improving: 2 };
  const sorters = {
    wci: (a, b) => a.wci - b.wci,
    "-wci": (a, b) => b.wci - a.wci,
    name: (a, b) => a.name.localeCompare(b.name),
    area: (a, b) => b.area_ha - a.area_ha,
    trend: (a, b) => trendRank[a.trend] - trendRank[b.trend] || a.wci - b.wci,
  };
  rows.sort(sorters[f.sort] || sorters.wci);
  return rows;
}

function render() {
  const rows = applyFilters();
  renderList(rows);
  renderMarkers(rows);
}

function renderList(rows) {
  el("count").textContent = `${rows.length} site${rows.length === 1 ? "" : "s"}`;
  const html = rows.map((s) => cardHTML(s)).join("");
  el("list").innerHTML = html || `<div style="padding:24px 16px;color:var(--muted);font-size:13px">No sites match these filters.</div>`;
  [...el("list").children].forEach((node) => {
    if (node.dataset && node.dataset.code)
      node.addEventListener("click", () => selectSite(node.dataset.code, true));
  });
  markActive();
}

function cardHTML(s) {
  return `<div class="card" data-code="${s.site_code}">
    <div class="wci-badge" style="background:${STATUS_COLOR[s.status]}">${Math.round(s.wci)}</div>
    <div>
      <div class="name">${s.name}</div>
      <div class="sub">${s.country} · ${fmtNum(s.area_ha)} ha
        <span class="trend ${s.trend}">${TREND_GLYPH[s.trend]} ${s.trend}</span>
      </div>
    </div>
    <div style="font-size:11px;color:var(--muted);text-align:right">${s.status}</div>
  </div>`;
}

function markActive() {
  [...el("list").children].forEach((n) =>
    n.classList && n.classList.toggle("active", n.dataset && n.dataset.code === selected)
  );
}

/* ---------------- map markers ---------------- */
function radiusFor(area_ha) {
  const r = 4 + Math.sqrt(area_ha) / 220;
  return Math.max(5, Math.min(22, r));
}

function renderMarkers(rows) {
  if (!markerLayer) return;
  markerLayer.clearLayers();
  markers = {};
  rows.forEach((s) => {
    const m = L.circleMarker([s.lat, s.lon], {
      radius: radiusFor(s.area_ha),
      color: "#ffffff",
      weight: 1.5,
      fillColor: STATUS_COLOR[s.status],
      fillOpacity: 0.85,
    });
    m.bindPopup(
      `<div class="pop-title">${s.name}</div>
       <div class="pop-row">${s.country} · ${s.wetland_type}</div>
       <div class="pop-row">WCI <span class="pop-wci" style="color:${STATUS_COLOR[s.status]}">${s.wci}</span>
         · ${s.status} · ${TREND_GLYPH[s.trend]} ${s.trend}</div>`,
      { closeButton: false }
    );
    m.on("click", () => selectSite(s.site_code, false));
    m.on("mouseover", () => m.openPopup());
    m.addTo(markerLayer);
    markers[s.site_code] = m;
  });
}

/* ---------------- selection + detail ---------------- */
function selectSite(code, fly) {
  selected = code;
  const s = DATA.sites.find((x) => x.site_code === code);
  if (!s) return;
  if (fly && map) map.flyTo([s.lat, s.lon], Math.max(map.getZoom(), 5), { duration: 0.6 });
  if (markers[code]) markers[code].openPopup();
  markActive();
  renderDetail(s);
}

function closeDetail() {
  selected = null;
  el("detail").classList.remove("open");
  el("browse").style.display = "flex";
  markActive();
}

function renderDetail(s) {
  el("browse").style.display = "none";
  el("detail").classList.add("open");
  el("d-title").textContent = s.name;
  el("d-meta").innerHTML =
    `${s.country} · ${s.region} · designated ${s.designated}<br>${s.wetland_type} · ${fmtNum(s.area_ha)} ha`;

  const needle = Math.max(0, Math.min(100, s.wci));
  const subOrder = ["water", "veg", "water_bal", "thermal"];
  const subBars = subOrder.map((k) => {
    const v = s.subscores[k];
    return `<div class="subscore">
      <div class="row"><span>${SUBSCORE_LABELS[k]}</span><b>${v.toFixed(0)}</b></div>
      <div class="bar"><i style="width:${v}%;background:${scoreColor(v)}"></i></div>
    </div>`;
  }).join("");

  const inds = Object.keys(IND_META).map((k) => indicatorCard(s, k)).join("");

  el("d-body").innerHTML = `
    <div class="wci-hero">
      <div class="wci-big" style="color:${STATUS_COLOR[s.status]}">${s.wci}</div>
      <div class="meta-col">
        <div class="status-pill" style="background:${STATUS_COLOR[s.status]}">${s.status}</div>
        <div style="margin-top:6px">Wetland Condition Index</div>
        <div class="trend ${s.trend}" style="margin-top:2px">${TREND_GLYPH[s.trend]} ${s.trend}
          (${s.trend_slope >= 0 ? "+" : ""}${s.trend_slope}%/yr water extent)</div>
      </div>
    </div>
    <div class="gauge"><div class="needle" style="left:${needle}%"></div></div>

    <div class="section-label">Condition trajectory (WCI ${DATA.meta.year_range[0]}–${DATA.meta.year_range[1]})</div>
    ${sparkline(s.series.years, s.series.wci, "#0f6e8c", 60, true)}

    <div class="section-label">Sub-indices</div>
    ${subBars}

    <div class="section-label">Remotely sensed indicators (latest: ${s.latest_year})</div>
    <div class="indicators">${inds}</div>

    <div class="note">
      Condition is scored from satellite observations of inundation, greenness, rainfall and
      surface temperature; see the methodology for weights and thresholds.
      <div class="source-tag">source: ${s.source}</div>
    </div>`;
}

function scoreColor(v) {
  if (v >= 70) return STATUS_COLOR.Good;
  if (v >= 50) return STATUS_COLOR.Fair;
  if (v >= 30) return STATUS_COLOR.Poor;
  return STATUS_COLOR.Critical;
}

function indicatorCard(s, key) {
  const meta = IND_META[key];
  const vals = s.series[key];
  const latest = vals[vals.length - 1];
  return `<div class="ind">
    <div class="label">${meta.label}</div>
    <div class="val">${meta.fmt(latest)} <small>${meta.unit}</small></div>
    ${sparkline(s.series.years, vals, meta.color, 34, false)}
  </div>`;
}

/* inline SVG sparkline; baseline0=true anchors y-axis at 0..100 for WCI */
function sparkline(years, values, color, height, wci) {
  const w = 100, h = height, pad = 3;
  const vs = values.map((v) => (v == null ? null : v));
  const known = vs.filter((v) => v != null);
  if (!known.length) return "";
  const min = wci ? 0 : Math.min(...known);
  const max = wci ? 100 : Math.max(...known);
  const span = max - min || 1;
  const n = vs.length;
  const pts = vs.map((v, i) => {
    if (v == null) return null;
    const x = pad + (i / (n - 1)) * (w - 2 * pad);
    const y = pad + (1 - (v - min) / span) * (h - 2 * pad);
    return `${x.toFixed(1)},${y.toFixed(1)}`;
  }).filter(Boolean);
  const area = wci
    ? `<polygon points="${pad},${h - pad} ${pts.join(" ")} ${w - pad},${h - pad}" fill="${color}" opacity="0.10"/>`
    : "";
  const lastKnown = vs.map((v, i) => (v == null ? null : i)).filter((v) => v != null).pop();
  const lx = pad + (lastKnown / (n - 1)) * (w - 2 * pad);
  const lyVal = vs[lastKnown];
  const ly = pad + (1 - (lyVal - min) / span) * (h - 2 * pad);
  return `<svg viewBox="0 0 ${w} ${h}" preserveAspectRatio="none">
    ${area}
    <polyline points="${pts.join(" ")}" fill="none" stroke="${color}" stroke-width="1.6"
      stroke-linejoin="round" stroke-linecap="round" vector-effect="non-scaling-stroke"/>
    <circle cx="${lx.toFixed(1)}" cy="${ly.toFixed(1)}" r="1.9" fill="${color}"/>
  </svg>`;
}

/* ---------------- about ---------------- */
function openAbout() {
  const m = DATA.meta;
  const w = m.index.weights;
  alert(
    `${m.index.name}\n\n` +
    `A transparent 0–100 composite of four satellite-derived sub-indices:\n` +
    `• Surface water (${(w.water * 100)}%): inundation extent & stability (JRC Global Surface Water / Sentinel-1)\n` +
    `• Vegetation (${(w.veg * 100)}%): NDVI vs baseline (MODIS / Sentinel-2)\n` +
    `• Water balance (${(w.water_bal * 100)}%): rainfall level & trend (CHIRPS)\n` +
    `• Thermal stress (${(w.thermal * 100)}%): land-surface-temperature anomaly (MODIS)\n\n` +
    `Status bands: Good ≥70 · Fair 50–69 · Poor 30–49 · Critical <30.\n` +
    `Trend is the change in surface-water extent (SDG 6.6.1).\n\n` +
    `This deployment shows ${m.n_demo} demonstration series and ${m.n_earth_engine} live Earth Engine retrievals.\n` +
    `See docs/METHODOLOGY.md and docs/DATA_SOURCES.md in the repository.`
  );
}

init();
