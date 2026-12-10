"use strict";

/* ------------------------------------------------------------------ utils */

const $ = (sel, root = document) => root.querySelector(sel);
const $$ = (sel, root = document) => [...root.querySelectorAll(sel)];
const SVGNS = "http://www.w3.org/2000/svg";

function el(tag, attrs = {}, children = []) {
  const node = tag.startsWith("svg:")
    ? document.createElementNS(SVGNS, tag.slice(4))
    : document.createElement(tag);
  for (const [k, v] of Object.entries(attrs)) {
    if (v === undefined || v === null || v === false) continue;
    if (k === "text") node.textContent = v;
    else if (k === "html") node.innerHTML = v;
    else node.setAttribute(k, v);
  }
  for (const c of [].concat(children)) if (c) node.append(c);
  return node;
}

const SUP = { "-": "⁻", 0: "⁰", 1: "¹", 2: "²", 3: "³", 4: "⁴", 5: "⁵", 6: "⁶", 7: "⁷", 8: "⁸", 9: "⁹", ".": "·" };
function pow10(x) {
  // 1e-6 -> "10⁻⁶"; 3.2e-6 -> "3.2×10⁻⁶"
  if (!x) return "0";
  const e = Math.floor(Math.log10(Math.abs(x)) + 1e-9);
  const m = x / 10 ** e;
  const exp = String(e).split("").map((c) => SUP[c]).join("");
  return (Math.abs(m - 1) < 1e-6 ? "" : `${+m.toFixed(2)}×`) + `10${exp}`;
}
const fmt = (v, d = 3) => (v === null || v === undefined ? "—" : Number(v).toFixed(d));
const pct = (v, d = 1) => `${(100 * v).toFixed(d)}%`;
const COLORS = ["var(--series-1)", "var(--series-2)", "var(--series-3)", "var(--series-4)"];
const REF = "var(--reference)";

async function api(path, body) {
  const res = await fetch(path, body === undefined ? {} : {
    method: "POST",
    headers: { "Content-Type": "application/json" },
    body: JSON.stringify(body),
  });
  const data = await res.json();
  if (!res.ok) throw new Error(data.error || res.statusText);
  return data;
}

/* ------------------------------------------------------------- tooltips */

const tip = $("#tooltip");
function showTip(html, x, y) {
  tip.innerHTML = html;
  tip.hidden = false;
  const r = tip.getBoundingClientRect();
  let left = x + 14, top = y + 14;
  if (left + r.width > innerWidth - 8) left = x - r.width - 14;
  if (top + r.height > innerHeight - 8) top = y - r.height - 14;
  tip.style.left = `${left}px`;
  tip.style.top = `${top}px`;
}
const hideTip = () => (tip.hidden = true);

/* ----------------------------------------------------------- line chart */

/**
 * opts: {x, series:[{name, y, color, dash, lo, hi}], points:[{x, y, name}],
 *        xLabel, yLabel, yMin, yMax, yFmt, height}
 */
function lineChart(host, opts) {
  host._chart = opts; // kept so the chart can be redrawn at a new width
  host.innerHTML = "";
  const W = Math.max(host.clientWidth || 640, 420), H = opts.height || 300;
  const m = { t: 12, r: 70, b: 44, l: 52 };
  const iw = W - m.l - m.r, ih = H - m.t - m.b;
  const xs = opts.x;
  const xMin = Math.min(...xs), xMax = Math.max(...xs);
  const yMin = opts.yMin ?? 0, yMax = opts.yMax ?? 1;
  const sx = (v) => m.l + ((v - xMin) / (xMax - xMin || 1)) * iw;
  const sy = (v) => m.t + (1 - (v - yMin) / (yMax - yMin)) * ih;
  const yFmt = opts.yFmt || ((v) => v.toFixed(1));

  // legend (always for >= 2 series; identity never by color alone)
  const legendItems = opts.series.filter((s) => !s.hideLegend);
  if (legendItems.length + (opts.points?.length ? 1 : 0) >= 2) {
    const lg = el("div", { class: "legend" });
    for (const s of legendItems) {
      lg.append(el("span", {}, [el("i", { class: s.dash ? "dash" : "", style: `border-color:${s.color}` }), s.name]));
    }
    if (opts.points?.length) lg.append(el("span", {}, [el("i", { class: "pt" }), opts.pointsLabel || "Reported in the paper"]));
    host.append(lg);
  }

  const svg = el("svg:svg", { viewBox: `0 0 ${W} ${H}`, role: "img", "aria-label": opts.ariaLabel || opts.yLabel });
  const grid = el("svg:g", { class: "grid" });
  const yTicks = opts.yTicks || 5;
  for (let i = 0; i <= yTicks; i++) {
    const v = yMin + ((yMax - yMin) * i) / yTicks;
    grid.append(el("svg:line", { x1: m.l, x2: m.l + iw, y1: sy(v), y2: sy(v) }));
    svg.append(el("svg:text", { x: m.l - 8, y: sy(v) + 4, "text-anchor": "end", text: yFmt(v) }));
  }
  svg.prepend(grid);
  const xTickVals = niceTicks(xMin, xMax, 6);
  for (const v of xTickVals) {
    svg.append(el("svg:text", { x: sx(v), y: m.t + ih + 18, "text-anchor": "middle", text: v.toLocaleString() }));
  }
  svg.append(el("svg:line", { class: "axis", x1: m.l, x2: m.l + iw, y1: m.t + ih, y2: m.t + ih, style: "stroke:var(--axis)" }));
  svg.append(el("svg:text", { class: "axis-title", x: m.l + iw / 2, y: H - 6, "text-anchor": "middle", text: opts.xLabel || "Generations" }));
  svg.append(el("svg:text", { class: "axis-title", x: -(m.t + ih / 2), y: 14, transform: "rotate(-90)", "text-anchor": "middle", text: opts.yLabel }));

  // bands first, then lines, then points
  for (const s of opts.series) {
    if (!s.lo) continue;
    let d = s.hi.map((v, i) => `${i ? "L" : "M"}${sx(xs[i])},${sy(v)}`).join("");
    d += s.lo.map((v, i) => `L${sx(xs[s.lo.length - 1 - i])},${sy(s.lo[s.lo.length - 1 - i])}`).join("") + "Z";
    svg.append(el("svg:path", { d, style: `fill:${s.color};opacity:.14` }));
  }
  const ends = [];
  for (const s of opts.series) {
    const d = s.y.map((v, i) => `${i ? "L" : "M"}${sx(xs[i])},${sy(v)}`).join("");
    svg.append(el("svg:path", {
      d, fill: "none",
      style: `stroke:${s.color};stroke-width:2;stroke-linejoin:round;stroke-linecap:round;${s.dash ? "stroke-dasharray:6 4;" : ""}`,
    }));
    if (s.endLabel !== false) ends.push({ y: sy(s.y[s.y.length - 1]), text: s.short || s.name, color: s.color });
  }
  // direct end labels, nudged apart so they never collide
  // Direct end labels only when they sit well apart; otherwise the legend
  // carries identity and stacked labels would just collide.
  ends.sort((a, b) => a.y - b.y);
  const apart = ends.every((e, i) => i === 0 || e.y - ends[i - 1].y >= 14);
  if (apart && ends.length <= 4) {
    for (const e of ends) svg.append(el("svg:text", { class: "series-label", x: m.l + iw + 8, y: e.y + 4, text: e.text }));
  }
  for (const p of opts.points || []) {
    svg.append(el("svg:circle", {
      cx: sx(p.x), cy: sy(p.y), r: 4.5,
      style: "fill:var(--surface-1);stroke:var(--text-primary);stroke-width:2",
    }));
  }

  // hover layer: crosshair + tooltip with every series at that x
  const cross = el("svg:line", { class: "crosshair", y1: m.t, y2: m.t + ih, visibility: "hidden" });
  const dots = opts.series.map((s) => el("svg:circle", { r: 4, visibility: "hidden", style: `fill:${s.color};stroke:var(--surface-1);stroke-width:2` }));
  svg.append(cross, ...dots);
  const hit = el("svg:rect", { x: m.l, y: m.t, width: iw, height: ih, fill: "transparent" });
  svg.append(hit);
  const onMove = (evt) => {
    const pt = svg.createSVGPoint();
    pt.x = evt.clientX; pt.y = evt.clientY;
    const loc = pt.matrixTransform(svg.getScreenCTM().inverse());
    let i = 0, best = Infinity;
    xs.forEach((x, j) => { const d = Math.abs(sx(x) - loc.x); if (d < best) { best = d; i = j; } });
    cross.setAttribute("x1", sx(xs[i])); cross.setAttribute("x2", sx(xs[i]));
    cross.setAttribute("visibility", "visible");
    opts.series.forEach((s, k) => {
      dots[k].setAttribute("cx", sx(xs[i])); dots[k].setAttribute("cy", sy(s.y[i]));
      dots[k].setAttribute("visibility", "visible");
    });
    const rows = opts.series.map((s) => `<div class="t-row"><span><i style="background:${s.color}"></i>${s.name}</span><b>${(opts.tipFmt || yFmt)(s.y[i])}</b></div>`);
    const rep = (opts.points || []).filter((p) => p.x === xs[i]);
    for (const p of rep) rows.push(`<div class="t-row"><span>Reported (${p.name})</span><b>${(opts.tipFmt || yFmt)(p.y)}</b></div>`);
    showTip(`<div class="t-title">${opts.xLabel || "Generation"} ${xs[i].toLocaleString()}</div>${rows.join("")}`, evt.clientX, evt.clientY);
  };
  hit.addEventListener("pointermove", onMove);
  hit.addEventListener("pointerleave", () => {
    cross.setAttribute("visibility", "hidden");
    dots.forEach((d) => d.setAttribute("visibility", "hidden"));
    hideTip();
  });
  host.append(svg);

  // accessible table view
  const table = el("table", { class: "data" });
  table.append(el("tr", {}, [el("th", { text: opts.xLabel || "Generation" }), ...opts.series.map((s) => el("th", { text: s.name }))]));
  xs.forEach((x, i) => table.append(el("tr", {}, [el("td", { text: x.toLocaleString() }), ...opts.series.map((s) => el("td", { text: (opts.tipFmt || yFmt)(s.y[i]) }))])));
  host.append(el("details", { class: "data-table" }, [el("summary", { text: "Show data table" }), el("div", { class: "table-wrap" }, table)]));
}

function niceTicks(lo, hi, n) {
  const span = hi - lo;
  const step0 = span / n;
  const mag = 10 ** Math.floor(Math.log10(step0));
  const step = [1, 2, 2.5, 5, 10].map((k) => k * mag).find((s) => span / s <= n) || mag * 10;
  const out = [];
  for (let v = Math.ceil(lo / step) * step; v <= hi + 1e-9; v += step) out.push(Math.round(v));
  return out;
}

/* ---------------------------------------------------------------- tabs */

function activate(name) {
  $$("nav button").forEach((b) => b.setAttribute("aria-selected", String(b.dataset.tab === name)));
  $$(".tab").forEach((t) => t.classList.toggle("active", t.id === `tab-${name}`));
  history.replaceState(null, "", `#${name}`);
  hideTip();
  redrawCharts($(`#tab-${name}`));
}
function redrawCharts(root = document) {
  $$(".chart", root).forEach((c) => { if (c._chart && c.clientWidth) lineChart(c, c._chart); });
}
let resizeTimer;
addEventListener("resize", () => { clearTimeout(resizeTimer); resizeTimer = setTimeout(() => redrawCharts($(".tab.active")), 150); });
$$("nav button").forEach((b) => b.addEventListener("click", () => activate(b.dataset.tab)));
document.addEventListener("click", (e) => {
  const a = e.target.closest("[data-goto]");
  if (a) { e.preventDefault(); activate(a.dataset.goto); scrollTo({ top: 0 }); }
});

$("#themeToggle").addEventListener("click", () => {
  const root = document.documentElement;
  const dark = root.dataset.theme
    ? root.dataset.theme === "dark"
    : matchMedia("(prefers-color-scheme: dark)").matches;
  root.dataset.theme = dark ? "light" : "dark";
  localStorage.setItem("theme", root.dataset.theme);
});
if (localStorage.getItem("theme")) document.documentElement.dataset.theme = localStorage.getItem("theme");

/* ----------------------------------------------------- reproduction data */

function series(summary, { decoder = "paper", coverage = 30, R = 1 } = {}) {
  return summary.series.find((s) => s.decoder === decoder && s.coverage === coverage && s.R === R);
}

function renderResults(data) {
  const ex = data.experiments;
  const neutral = ex["u=1e-06,s=0"], selected = ex["u=1e-06,s=0.01"];
  const gens = neutral.generations;
  const inside = data.comparison.filter((r) => r.within_interval).length;
  const total = data.comparison.length;
  const tv = data.thresholds.flatMap((r) => r.reported.map((v, i) => v === r.reproduced[i])).filter(Boolean).length;
  const n4 = series(neutral, { R: 4 }).accuracy.at(-1);
  const s4 = series(selected, { R: 4 }).accuracy.at(-1);

  // overview
  $("#kfNeutral").textContent = pct(n4);
  $("#kfSelect").textContent = pct(s4);
  $("#heroStats").replaceChildren(
    stat(`${inside}/${total}`, "reported values inside our 95% interval"),
    stat(`${tv}/24`, "Table V thresholds matched exactly"),
    stat(`${pct(n4)} → ${pct(s4)}`, "R = 4 at gen 3,000: neutral → 1% selection"),
    stat(`${data.runs}`, `runs per configuration, ${Object.keys(ex).length} configurations`),
  );
  $("#provenance").textContent =
    `Results generated ${data.generated_at.replace("T", " ")} with numpy ${data.numpy} in ${data.runtime_seconds} s. ` +
    "Regenerate with: python -m dnastore reproduce";

  lineChart($("#chartOverview"), {
    x: gens, yLabel: "Recovery accuracy", height: 270,
    series: [
      { name: "R = 1, neutral", short: "R1 neutral", y: series(neutral).accuracy, color: COLORS[0] },
      { name: "R = 4, neutral", short: "R4 neutral", y: series(neutral, { R: 4 }).accuracy, color: COLORS[3] },
      { name: "R = 1, s = 0.01", short: "R1 s=.01", y: series(selected).accuracy, color: COLORS[0], dash: true },
      { name: "R = 4, s = 0.01", short: "R4 s=.01", y: series(selected, { R: 4 }).accuracy, color: COLORS[3], dash: true },
    ],
    tipFmt: (v) => fmt(v),
  });

  // reproduction banner
  $("#reproBanner").replaceChildren(
    el("div", { class: "big", text: `${inside}/${total}` }),
    el("div", {}, [
      el("div", { html: "<b>reported values reproduced within the 95% interval</b>" }),
      el("div", { class: "muted small", text: `Independent re-implementation from the report's equations; ${data.runs} seeded runs per configuration. The interval is the reproduction's own Monte Carlo uncertainty.` }),
    ]),
    el("span", {
      class: `badge ${inside === total ? "good" : "warn"}`,
      html: inside === total
        ? '<svg viewBox="0 0 16 16"><path d="M3 8.5l3 3 7-7" fill="none" stroke="currentColor" stroke-width="2"/></svg>All values reproduced'
        : `<svg viewBox="0 0 16 16"><path d="M8 2l7 12H1z M8 6v4 M8 11.5v1" fill="none" stroke="currentColor" stroke-width="1.6"/></svg>${total - inside} outside interval (see table)`,
    }),
  );

  // Fig 1
  const u6 = series(neutral), u5 = series(ex["u=1e-05,s=0"]);
  lineChart($("#chartFig1"), {
    x: gens, yLabel: "Recovery accuracy (R = 1)",
    series: [
      { name: "Simulated, u = 10⁻⁶", short: "u=10⁻⁶", y: u6.accuracy, lo: u6.accuracy_lo, hi: u6.accuracy_hi, color: COLORS[0] },
      { name: "Simulated, u = 10⁻⁵", short: "u=10⁻⁵", y: u5.accuracy, lo: u5.accuracy_lo, hi: u5.accuracy_hi, color: COLORS[1] },
      { name: "e^(−qg), u = 10⁻⁶", y: neutral.analytic, color: REF, dash: true, endLabel: false },
      { name: "e^(−qg), u = 10⁻⁵", y: ex["u=1e-05,s=0"].analytic, color: REF, dash: true, endLabel: false, hideLegend: true },
    ],
    points: data.reference.table_iii.map((r) => ({ x: r.generation, y: r.reported, name: `u=${pow10(r.u)}` })),
    tipFmt: (v) => fmt(v),
  });

  // Fig 2
  lineChart($("#chartFig2"), {
    x: gens, yLabel: "Recovery accuracy",
    series: [1, 2, 3, 4].map((R) => {
      const s = series(selected, { R });
      return { name: `R = ${R}`, y: s.accuracy, lo: s.accuracy_lo, hi: s.accuracy_hi, color: COLORS[R - 1] };
    }),
    points: data.reference.accuracy_points.filter((p) => p.s === 0.01).map((p) => ({ x: p.generation, y: p.reported, name: `R=${p.R}` })),
    tipFmt: (v) => fmt(v),
  });

  // comparison table
  const ct = $("#compareTable");
  ct.replaceChildren(el("tr", {}, ["Quantity", "Reported", "Reproduced", "95% interval", "Difference", ""].map((h) => el("th", { text: h }))));
  for (const r of data.comparison) {
    ct.append(el("tr", {}, [
      el("td", { text: r.label.replace(/1e-0(\d)/g, (_, d) => `10⁻${SUP[d]}`) }),
      el("td", { text: fmt(r.reported) }),
      el("td", { text: fmt(r.reproduced) }),
      el("td", { text: `${fmt(r.lo)} – ${fmt(r.hi)}` }),
      el("td", { text: `${r.difference >= 0 ? "+" : ""}${fmt(r.difference)}` }),
      el("td", { html: r.within_interval ? '<span class="ok">✓ inside</span>' : `<span class="miss">✕ outside</span>` }),
    ]));
  }

  // Table IV
  const t4 = $("#tableIV");
  t4.replaceChildren(el("tr", {}, ["Mean reads per copy", "R=1 report", "R=1 ours", "R=2 report", "R=2 ours"].map((h) => el("th", { text: h }))));
  for (const row of data.reference.table_iv) {
    const r1 = series(selected, { coverage: row.coverage, R: 1 }).accuracy[gens.indexOf(300)];
    const r2 = series(selected, { coverage: row.coverage, R: 2 }).accuracy[gens.indexOf(300)];
    t4.append(el("tr", {}, [row.coverage, fmt(row.R1), fmt(r1), fmt(row.R2), fmt(r2)].map((t) => el("td", { text: String(t) }))));
  }

  // Table V
  const t5 = $("#tableV");
  t5.replaceChildren(el("tr", {}, ["u", "s", "R=1", "R=2", "R=3", "R=4"].map((h) => el("th", { text: h }))));
  const g = (v) => (v === null ? ">3,000" : v.toLocaleString());
  for (const r of data.thresholds) {
    t5.append(el("tr", {}, [
      el("td", { text: pow10(r.u) }), el("td", { text: String(r.s) }),
      ...r.reported.map((v, i) => {
        const same = v === r.reproduced[i];
        return el("td", { html: same ? `${g(v)} <span class="ok">✓</span>` : `${g(v)} / <span class="miss">${g(r.reproduced[i])}</span>` });
      }),
    ]));
  }

  renderExtensions(data);
}

function renderExtensions(data) {
  const ex = data.experiments;
  const neutral = ex["u=1e-06,s=0"];
  const gens = neutral.generations;
  const paper = series(neutral), crc = series(neutral, { decoder: "crc" });
  lineChart($("#chartCrc"), {
    x: gens, yLabel: "Recovery accuracy (R = 1)",
    series: [
      { name: "Report's majority rule", short: "majority", y: paper.accuracy, color: COLORS[0] },
      { name: "CRC-filtered decoder", short: "CRC", y: crc.accuracy, color: COLORS[2] },
    ],
    tipFmt: (v) => fmt(v),
  });
  $("#noteCrc").innerHTML = `At generation 3,000 the CRC-filtered decoder recovers <b>${pct(crc.accuracy.at(-1))}</b> of fragments from one copy, against <b>${pct(paper.accuracy.at(-1))}</b> for the majority rule. The CRC that every fragment already carries cuts the loss from ${pct(1 - paper.accuracy.at(-1))} to ${pct(1 - crc.accuracy.at(-1))}, at no density cost. It still cannot recover a fragment once no intact cell remains.`;

  const rs = ex.outer_rs;
  const rep1 = series(neutral).full_file, rep2 = series(neutral, { R: 2 }).full_file;
  const rs1 = series(rs).full_file, rs2 = series(rs, { R: 2 }).full_file;
  const dens = Object.fromEntries(data.density.map((d) => [d.scheme, d.density]));
  lineChart($("#chartRs"), {
    x: gens, yLabel: "Full-file recovery probability",
    series: [
      { name: `R=1 (${dens["R=1 repetition"]} b/base)`, short: "R1", y: rep1, color: COLORS[0] },
      { name: `R=2 (${dens["R=2 repetition"]} b/base)`, short: "R2", y: rep2, color: COLORS[1] },
      { name: `R=1 + RS (${dens["R=1 + RS(255,200)"]} b/base)`, short: "R1+RS", y: rs1, color: COLORS[2] },
      { name: `R=2 + RS (${dens["R=2 + RS(255,200)"]} b/base)`, short: "R2+RS", y: rs2, color: COLORS[3] },
    ],
    tipFmt: (v) => pct(v),
  });
  const rsCrc = series(rs, { decoder: "crc" }).full_file.at(-1);
  $("#noteRs").innerHTML = `At generation 3,000, two plain copies give a complete file in <b>${pct(rep2.at(-1))}</b> of runs. Two copies plus RS(255,200) give <b>${pct(rs2.at(-1))}</b>, and one copy plus RS with the CRC-filtered decoder gives <b>${pct(rsCrc)}</b> at ${dens["R=1 + RS(255,200)"]} bits per base. Copies protect single fragments; an outer code protects the file.`;

  const linked = ex.linked;
  lineChart($("#chartLinked"), {
    x: gens, yLabel: "Recovery accuracy",
    series: [
      { name: "R = 1, independent", short: "R1", y: series(neutral).accuracy, color: COLORS[0] },
      { name: "R = 4, independent", short: "R4", y: series(neutral, { R: 4 }).accuracy, color: COLORS[3] },
      { name: "R = 1, with linked damage", short: "R1 linked", y: series(linked).accuracy, color: COLORS[0], dash: true },
      { name: "R = 4, with linked damage", short: "R4 linked", y: series(linked, { R: 4 }).accuracy, color: COLORS[3], dash: true },
    ],
    tipFmt: (v) => fmt(v),
  });
  const l4 = series(linked, { R: 4 }).accuracy.at(-1), i4 = series(neutral, { R: 4 }).accuracy.at(-1);
  $("#noteLinked").innerHTML = `With four copies, accuracy at generation 3,000 drops from <b>${pct(i4)}</b> to <b>${pct(l4)}</b> when 20% extra damage is shared across copies. Lost fragments under linked damage can't be fixed by adding copies, so the copies should go in separate genomic locations or carry different sequences.`;

  const dt = $("#densityTable");
  dt.replaceChildren(el("tr", {}, [el("th", { text: "Scheme" }), el("th", { text: "Bits per inserted base" })]));
  for (const d of data.density) dt.append(el("tr", {}, [el("td", { text: d.scheme }), el("td", { text: d.density.toFixed(3) })]));
}

function stat(value, label) {
  return el("div", { class: "stat" }, [el("div", { class: "value", text: value }), el("div", { class: "label", text: label })]);
}

/* -------------------------------------------------------------- encoder */

let encTimer;
async function runEncoder() {
  try {
    const d = await api("/api/encode", {
      text: $("#encText").value,
      whitening: $("#encWhiten").checked,
      parity: +$("#encParity").value || 0,
    });
    $("#encStats").replaceChildren(
      stat(`${d.bytes} B`, "input"),
      stat(`${d.data_fragments}${d.parity_fragments ? ` + ${d.parity_fragments}` : ""}`, "fragments (data + parity)"),
      stat(`${d.stats.max_homopolymer}`, `longest run of one base (${d.stats_unwhitened.max_homopolymer} unwhitened)`),
      stat(pct(d.stats.gc), "GC content"),
      stat(`${d.density[0].density}`, "bits/base at R = 1"),
    );
    const box = $("#encFragments");
    box.replaceChildren(...d.fragments.map((f, i) => el("div", { class: `frag${f.parity ? " parity" : ""}` }, [
      el("span", { class: "n", text: f.parity ? `P${i - d.data_fragments}` : `#${i}` }),
      el("span", { class: "seq" }, [el("span", { class: "idx", text: f.index }), el("span", { class: "pay", text: f.payload }), el("span", { class: "crc", text: f.crc })]),
    ])));
    if (d.total_fragments > d.fragments.length) box.append(el("p", { class: "muted small", text: `… ${d.total_fragments - d.fragments.length} more fragments` }));
  } catch (err) {
    $("#encFragments").textContent = err.message;
  }
}
["input", "change"].forEach((ev) => {
  for (const id of ["#encText", "#encWhiten", "#encParity"]) {
    $(id).addEventListener(ev, () => { clearTimeout(encTimer); encTimer = setTimeout(runEncoder, 200); });
  }
});

/* ------------------------------------------------------------ simulator */

const simForm = $("#simForm");
function simParams() {
  const f = new FormData(simForm);
  const linked = +f.get("logl");
  return {
    u: 10 ** +f.get("logu"),
    s: +f.get("s"),
    P: Math.round(10 ** +f.get("logP")),
    coverage: +f.get("coverage"),
    generations: +f.get("generations"),
    linked_rate: linked <= -9 ? 0 : 10 ** linked,
    parity: +f.get("parity"),
    runs: +f.get("runs"),
    decoder: f.get("decoder"),
  };
}
function syncSimOutputs() {
  const p = simParams();
  $("#o_u").textContent = pow10(p.u);
  $("#o_s").textContent = p.s.toFixed(4).replace(/0+$/, "").replace(/\.$/, "");
  $("#o_P").textContent = p.P.toLocaleString();
  $("#o_C").textContent = p.coverage;
  $("#o_g").textContent = p.generations.toLocaleString();
  $("#o_l").textContent = p.linked_rate ? pow10(p.linked_rate) : "off";
  $("#o_m").textContent = p.parity ? `RS(${200 + p.parity},200)` : "none";
  $("#o_r").textContent = p.runs;
}
simForm.addEventListener("input", syncSimOutputs);
let lastSim = null;
simForm.addEventListener("change", (e) => { if (e.target.name === "decoder" && lastSim) drawSim(lastSim); });
simForm.addEventListener("submit", async (e) => {
  e.preventDefault();
  const p = simParams();
  const btn = $("#simRun");
  btn.disabled = true;
  $("#simStatus").innerHTML = `<span class="spinner"></span>Simulating ${p.runs} runs × ${200 + p.parity} fragments × 4 copies…`;
  const t = performance.now();
  try {
    lastSim = await api("/api/simulate", p);
    drawSim(lastSim);
    $("#simStatus").textContent = `Done in ${((performance.now() - t) / 1000).toFixed(1)} s.`;
  } catch (err) {
    $("#simStatus").textContent = `Error: ${err.message}`;
  } finally {
    btn.disabled = false;
  }
});

function drawSim(d) {
  const decoder = new FormData(simForm).get("decoder");
  const cov = d.config.coverages[0];
  const rs = d.config.outer_k > 0;
  const acc = [1, 2, 3, 4].map((R) => {
    const s = series(d, { decoder, coverage: cov, R });
    return { name: `R = ${R}`, y: s.accuracy, lo: s.accuracy_lo, hi: s.accuracy_hi, color: COLORS[R - 1], s };
  });
  const accSeries = acc.map(({ s, ...rest }) => rest);
  if (!d.config.linked_rate) accSeries.push({ name: "e^(−qg) reference", y: d.analytic, color: REF, dash: true, endLabel: false });
  lineChart($("#chartSimAcc"), { x: d.generations, yLabel: "Mean recovery accuracy", series: accSeries, tipFmt: (v) => fmt(v) });
  lineChart($("#chartSimFull"), {
    x: d.generations, yLabel: rs ? "P(≥ 200 of n fragments)" : "P(all 200 fragments)",
    series: acc.map((a) => ({ name: a.name, y: a.s.full_file, lo: a.s.full_file_lo, hi: a.s.full_file_hi, color: a.color })),
    tipFmt: (v) => pct(v),
  });
  const g = (v) => (v === null ? `>${d.config.generations.toLocaleString()}` : v.toLocaleString());
  $("#simSummary").replaceChildren(
    stat(d.q.toExponential(2), "q, damage per fragment per generation"),
    stat(Math.round(1 / d.q).toLocaleString(), "1/q characteristic time (generations)"),
    ...acc.map((a) => stat(g(a.s.threshold_generation), `R = ${a.name.slice(-1)}: first checkpoint < 99%`)),
  );
}

/* ------------------------------------------------------- living archive */

const arcForm = $("#arcForm");
function arcParams() {
  const f = new FormData(arcForm);
  return {
    text: $("#arcText").value,
    copies: +f.get("copies"),
    u: 10 ** +f.get("logu"),
    s: +f.get("s"),
    coverage: +f.get("coverage"),
    parity: +f.get("parity"),
    generations: +f.get("generations"),
    decoder: f.get("decoder"),
    steps: 4,
  };
}
function syncArcOutputs() {
  const p = arcParams();
  $("#a_R").textContent = p.copies;
  $("#a_u").textContent = pow10(p.u);
  $("#a_s").textContent = p.s;
  $("#a_C").textContent = p.coverage;
  $("#a_m").textContent = p.parity || "none";
  $("#a_g").textContent = p.generations.toLocaleString();
}
arcForm.addEventListener("input", syncArcOutputs);
arcForm.addEventListener("submit", async (e) => {
  e.preventDefault();
  const btn = $("button.primary", arcForm);
  btn.disabled = true;
  $("#arcStatus").innerHTML = '<span class="spinner"></span>Evolving the population and sequencing…';
  try {
    const d = await api("/api/archive", arcParams());
    $("#arcStatus").textContent = `${d.bytes} bytes → ${d.data_fragments} data${d.parity_fragments ? ` + ${d.parity_fragments} parity` : ""} fragments × ${d.config.copies} copies = ${d.inserted_bases.toLocaleString()} inserted bases (${d.density} bits/base).`;
    renderSnapshots(d);
  } catch (err) {
    $("#arcStatus").textContent = `Error: ${err.message}`;
  } finally {
    btn.disabled = false;
  }
});

function renderSnapshots(d) {
  $("#arcSnapshots").replaceChildren(...d.snapshots.map((s) => {
    const blocks = el("div", { class: "blocks", "aria-label": `${s.blocks.filter((b) => b === "ok").length} of ${s.blocks.length} blocks recovered` },
      s.blocks.map((b, i) => el("b", { class: b, title: `Block ${i}: ${b}` })));
    const pre = el("pre");
    s.segments.forEach((seg, i) => {
      if (s.blocks[i] === "ok") pre.append(seg);
      else pre.append(el("mark", { class: s.blocks[i] === "corrupt" ? "bad" : "", title: s.blocks[i] === "lost" ? "lost block" : "wrong block that passed the CRC", text: s.blocks[i] === "lost" ? "·".repeat([...seg].length) : seg }));
    });
    const badge = s.exact
      ? el("span", { class: "badge good", html: '<svg viewBox="0 0 16 16"><path d="M3 8.5l3 3 7-7" fill="none" stroke="currentColor" stroke-width="2"/></svg>file exact' })
      : el("span", { class: "badge warn", html: '<svg viewBox="0 0 16 16"><path d="M4 4l8 8M12 4l-8 8" fill="none" stroke="currentColor" stroke-width="2"/></svg>file damaged' });
    return el("div", { class: "snap" }, [
      el("div", { class: "snap-head" }, [
        el("span", { class: "gen", text: `Generation ${s.generation.toLocaleString()}` }),
        badge,
        el("span", { class: "meta", text: `${pct(s.recovered_fraction)} blocks recovered · ${pct(s.mean_damaged_fraction)} of copies damaged · ${s.reads.toLocaleString()} reads${s.corrupt_blocks ? ` · ${s.corrupt_blocks} silent errors` : ""}${s.rebuilt_by_outer_code ? ` · ${s.rebuilt_by_outer_code} rebuilt by RS` : ""}` }),
      ]),
      blocks,
      pre,
    ]);
  }));
}

/* ------------------------------------------------------------------ boot */

(async function boot() {
  syncSimOutputs();
  syncArcOutputs();
  runEncoder();
  const want = location.hash.slice(1);
  if (want && $(`#tab-${want}`)) activate(want);
  try {
    renderResults(await api("/api/results"));
  } catch (err) {
    $("#heroStats").replaceChildren(stat("—", err.message));
    $("#reproBanner").textContent = err.message;
  }
})();
