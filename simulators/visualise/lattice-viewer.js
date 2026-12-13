"use strict";

const file = document.querySelector("#file");
const canvas = document.querySelector("#view");
const ctx = canvas.getContext("2d");
const step = document.querySelector("#step");
const status = document.querySelector("#status");
const residue = document.querySelector("#residue");
const previous = document.querySelector("#previous");
const next = document.querySelector("#next");
const play = document.querySelector("#play");
const contactsToggle = document.querySelector("#contacts");
const legend = document.querySelector("#legend");
const centreSelect = document.querySelector("#centre");
const timeline = document.querySelector("#timeline");
const stateLabel = document.querySelector("#state");

// Periodic box size of each simulator (LX = LY = LZ in its Pos.hpp), by result.json's "simulator"
const BOX = { latticewater: 80, "hb-lattice": 30 };
const FOLLOW_RADIUS = 4;  // lattice sites shown on each side of the followed chain

// A difference along one axis, taken the short way round the periodic box (unchanged without a box)
function nearest(difference, box) {
  return box ? difference - box * Math.round(difference / box) : difference;
}

// RasMol "amino" colors: similar amino acids share a color (acidic red, basic blue,
// hydrophobic green, ...). Gly and Ala are darkened to show on white. Names not listed
// here (custom alphabets) get a hue from their name.
const AA_COLORS = {
  ASP: "#e60a0a", GLU: "#e60a0a", LYS: "#145aff", ARG: "#145aff",
  CYS: "#e6c800", MET: "#e6c800", SER: "#fa9600", THR: "#fa9600",
  PHE: "#3232aa", TYR: "#3232aa", ASN: "#00c8c8", GLN: "#00c8c8",
  LEU: "#0f820f", VAL: "#0f820f", ILE: "#0f820f", TRP: "#b45ab4",
  HIS: "#8282d2", PRO: "#dc9682", ALA: "#8f8f8f", GLY: "#c4c4c4",
};
function aaColor(aa) {
  const known = AA_COLORS[aa.toUpperCase()];
  if (known) return known;
  let hash = 0;
  for (const ch of aa) hash = (hash * 31 + ch.charCodeAt(0)) % 360;
  return `hsl(${hash} 60% 45%)`;
}

let frames = [];
let index = 0;
let timer;
let yaw = -0.6;
let pitch = 0.35;
let zoom = 1;
let drag = null;
let dots = [];
let bounds;

function parseTrace(text) {
  const result = [];
  for (const line of text.trim().split(/\r?\n/)) {
    const fields = line.split("\t");
    if (fields[0] === "frame" && fields.length === 2 &&
        Number(fields[1]) === result.length) {
      result.push({ number: Number(fields[1]), residues: [] });
      continue;
    }
    const frame = result.at(-1);
    const [chain, number, aa, x, y, z, dx, dy, dz, state] = fields;
    if (!frame || fields.length !== 10 || !aa ||
        ![chain, number, x, y, z, dx, dy, dz].every(
          value => value !== "" && Number.isInteger(Number(value))) ||
        !["coil", "strand"].includes(state)) {
      throw new Error("Could not read this lattice trajectory.");
    }
    frame.residues.push({
      chain: Number(chain), number: Number(number), aa, state,
      position: [Number(x), Number(y), Number(z)],
      spin: [Number(dx), Number(dy), Number(dz)],
    });
  }
  return result;
}

// A lattice PDB as a single frame. CA atoms are residues (coordinates are 3 x lattice
// position, B-factor 11 marks a strand), CB atoms give the side-chain direction,
// TER starts a new chain.
function parsePdb(text) {
  const residues = [];
  let chain = 0;
  for (const line of text.split(/\r?\n/)) {
    if (line.startsWith("ENDMDL")) break;
    if (line.startsWith("TER")) chain++;
    if (!line.startsWith("ATOM")) continue;
    const [x, y, z, , bFactor] = line.slice(30).trim().split(/\s+/).map(Number);
    const atom = line.slice(12, 16).trim();
    if (atom === "CA") {
      residues.push({
        chain, number: Number(line.slice(22, 26)), aa: line.slice(17, 20).trim(),
        state: bFactor === 11 ? "strand" : "coil",
        position: [x, y, z].map(v => Math.trunc(v / 3)), spin: [0, 0, 0], ca: [x, y, z],
      });
    } else if (atom === "CB" && residues.length) {
      const last = residues.at(-1);
      last.spin = [x, y, z].map((v, axis) => v - last.ca[axis]);
    }
  }
  if (!residues.length) throw new Error("No CA atoms in this PDB.");
  return [{ number: 0, residues }];
}

function getBounds(trajectory) {
  const low = [Infinity, Infinity, Infinity];
  const high = [-Infinity, -Infinity, -Infinity];
  for (const frame of trajectory) {
    for (const { position } of frame.residues) {
      position.forEach((value, axis) => {
        low[axis] = Math.min(low[axis], value - 1);
        high[axis] = Math.max(high[axis], value + 1);
      });
    }
  }
  return Number.isFinite(low[0]) ? { low, high } :
    { low: [-1, -1, -1], high: [1, 1, 1] };
}

// Where to draw each residue of a frame, and the part of the lattice to show. Centred on a chain:
// that chain is joined up across the periodic box and put in the middle of a fixed-size view, and
// every other residue is drawn at its periodic image nearest to it. Otherwise: the stored
// positions, in a view that fits the whole trajectory.
function shownPositions(frame) {
  if (centreSelect.value === "") return { positions: frame.residues.map(r => r.position), view: bounds };
  const box = BOX[run?.simulator];
  const followed = frame.residues.filter(r => r.chain === Number(centreSelect.value));
  const whole = [followed[0].position];
  for (let i = 1; i < followed.length; i++) {
    whole.push(followed[i].position.map((value, axis) =>
      whole[i - 1][axis] + nearest(value - followed[i - 1].position[axis], box)));
  }
  const centre = [0, 1, 2].map(axis =>
    Math.round(whole.reduce((sum, position) => sum + position[axis], 0) / whole.length));
  const positions = frame.residues.map(r =>
    r.position.map((value, axis) => centre[axis] + nearest(value - centre[axis], box)));
  return { positions, view: { low: centre.map(v => v - FOLLOW_RADIUS), high: centre.map(v => v + FOLLOW_RADIUS) } };
}

function draw() {
  const { width, height } = canvas.getBoundingClientRect();
  const ratio = window.devicePixelRatio || 1;
  canvas.width = Math.round(width * ratio);
  canvas.height = Math.round(height * ratio);
  ctx.setTransform(ratio, 0, 0, ratio, 0, 0);
  dots = [];
  if (!frames.length) return;

  const { positions, view } = shownPositions(frames[index]);
  const { low, high } = view;
  const center = low.map((value, axis) => (value + high[axis]) / 2);
  const span = Math.hypot(...low.map((value, axis) => high[axis] - value));
  const scale = zoom * Math.min(width, height) * 0.8 / span;
  const cy = Math.cos(yaw), sy = Math.sin(yaw);
  const cp = Math.cos(pitch), sp = Math.sin(pitch);
  // Camera looks down from above at angle `pitch`; `near` grows toward the viewer.
  function project(position) {
    const [x, y, z] = position.map((value, axis) => value - center[axis]);
    const across = cy * x - sy * y;
    const depth = sy * x + cy * y;
    return {
      x: width / 2 + across * scale,
      y: height / 2 - (sp * depth + cp * z) * scale,
      near: sp * z - cp * depth,
    };
  }

  function line(a, b, color, width, dash = []) {
    ctx.beginPath();
    ctx.moveTo(a.x, a.y);
    ctx.lineTo(b.x, b.y);
    ctx.strokeStyle = color;
    ctx.lineWidth = width;
    ctx.lineCap = "round";
    ctx.setLineDash(dash);
    ctx.stroke();
  }

  const [x0, y0, z0] = low;
  const [x1, y1] = high;
  const stride = Math.max(1, Math.ceil(Math.max(x1 - x0, y1 - y0) / 25));
  for (let x = x0; x <= x1; x += stride) {
    line(project([x, y0, z0]), project([x, y1, z0]), "#eef1f4", 1);
  }
  for (let y = y0; y <= y1; y += stride) {
    line(project([x0, y, z0]), project([x1, y, z0]), "#eef1f4", 1);
  }
  const origin = project(low);
  const axes = [[x1, y0, z0], [x0, y1, z0], [x0, y0, high[2]]];
  ctx.fillStyle = "#526071";
  for (const [axis, position] of axes.entries()) {
    const end = project(position);
    line(origin, end, "#a7b0ba", 1);
    ctx.fillText("xyz"[axis], end.x + 4, end.y);
  }

  const entries = frames[index].residues.map((data, i) => ({
    data, position: positions[i], point: project(positions[i]),
    tip: project(positions[i].map((value, axis) => value + 0.45 * data.spin[axis])),
    residueColor: aaColor(data.aa),
  }));
  // 0 = farthest residue, 1 = nearest residue in this frame
  const nears = entries.map(e => e.point.near);
  const nearMin = Math.min(...nears), nearRange = Math.max(...nears) - nearMin || 1;
  const nearness = point => (point.near - nearMin) / nearRange;

  // Contacts, counted the way the simulator counts them: two residues on neighbouring lattice
  // sites that are not bonded (bonded = consecutive in the same chain). Between chains that is
  // Cext, within a chain Cint. Every empty neighbouring site is a water site. Neighbours across
  // a periodic boundary are not found here, the same as for bonds (unless the view is centred on a
  // chain, which draws neighbouring images next to each other).
  // LatticeWater is built with AGGR (Stats.hpp), so its Cext number leaves out contacts with a
  // threonine. Those contacts still add to Eext and are not water, so they are shown here.
  const siteIndex = new Map(entries.map((entry, i) => [entry.position.join(), i]));
  const contactPairs = [];
  entries.forEach((a, i) => {
    a.contacts = [];
    a.water = 0;
    for (const axis of [0, 1, 2]) {
      for (const sign of [1, -1]) {
        const site = a.position.map((value, k) => value + (k === axis ? sign : 0));
        const j = siteIndex.get(site.join());
        if (j === undefined) {
          a.water++;
          continue;
        }
        const b = entries[j];
        if (a.data.chain === b.data.chain && Math.abs(a.data.number - b.data.number) === 1) continue;
        a.contacts.push(b);
        if (j > i) contactPairs.push([a, b]);  // each pair once
      }
    }
  });

  // Each residue is a node colored by its amino acid, and only residues are drawn as nodes, so
  // every colored dot can be hovered. Bonds are thin lines between them, each half in the color of
  // the residue at that end, as protein viewers draw them. Everything is drawn from far to near, so
  // nearer parts cover farther ones; farther parts are smaller and paler.
  const items = [];
  for (let i = 1; i < entries.length; i++) {
    const a = entries[i - 1], b = entries[i];
    const distance = a.position.reduce(
      (sum, value, axis) => sum + Math.abs(value - b.position[axis]), 0);
    // A bond crossing a periodic boundary would span the box in this view.
    if (a.data.chain === b.data.chain && b.data.number === a.data.number + 1 && distance === 1) {
      // Just behind both of its residues, so their nodes cover the bond's ends
      const t = Math.min(nearness(a.point), nearness(b.point)) - 0.001;
      const middle = { x: (a.point.x + b.point.x) / 2, y: (a.point.y + b.point.y) / 2 };
      const width = 2.5 * (0.6 + 0.5 * t);
      items.push({ t, draw: () => {
        line(a.point, middle, a.residueColor, width);
        line(middle, b.point, b.residueColor, width);
      } });
    }
  }
  if (contactsToggle.checked) {
    for (const [a, b] of contactPairs) {
      // Behind the bonds and nodes: dark dashes between chains, light round dots within a chain
      // (zero-length dashes with round caps draw as dots)
      const t = Math.min(nearness(a.point), nearness(b.point)) - 0.002;
      const size = 0.6 + 0.5 * t;
      items.push({ t, draw: () => a.data.chain !== b.data.chain
        ? line(a.point, b.point, "#526071", 1.6 * size, [6, 4])
        : line(a.point, b.point, "#a7b0ba", 2.4 * size, [0, 5 * size]) });
    }
  }
  for (const entry of entries) {
    const t = nearness(entry.point);
    items.push({ t, draw: () => drawResidue(entry, 0.6 + 0.5 * t) });
  }

  function drawResidue({ point, tip, data, residueColor }, size) {
    // Side-chain direction as a short line without an end dot (zero length when there is none)
    line(point, tip, residueColor, 3 * size);
    ctx.fillStyle = residueColor;
    ctx.beginPath();
    if (data.state === "strand") {
      ctx.rect(point.x - 6.5 * size, point.y - 6.5 * size, 13 * size, 13 * size);
    } else {
      ctx.arc(point.x, point.y, 7 * size, 0, 2 * Math.PI);
    }
    ctx.fill();
    ctx.strokeStyle = "white";
    ctx.lineWidth = 1.5;
    ctx.stroke();
  }

  for (const { t, draw } of items.sort((a, b) => a.t - b.t)) {
    ctx.globalAlpha = 0.3 + 0.7 * t;
    draw();
  }
  ctx.globalAlpha = 1;
  // hover picks the last match, which is now the nearest residue
  dots = entries.sort((a, b) => a.point.near - b.point.near);
}

// Numbers from the run's files, under the simulator's own names. statsTable has one row
// per round, design.out has one set; result.json gives the settings.
const STAT_KEYS = ["Etot", "Eint", "Eext", "Esol", "Ctot", "Cint", "Cext", "Htot", "Hint", "Hext",
  "wcN", "wcHN", "solvN", "solvHN", "solvE", "totelE"];
const DESIGN_KEYS = ["Eint", "Eext", "Esol", "Etot", "Cint", "Cext", "Ctot",
  "wcN", "wcHN", "solvN", "solvHN", "solvE", "totelE"];
let statsRows = [];
let statsFile = "";
let run = null;

function parseStats(text) {
  const lines = text.trim().split(/\r?\n/).filter(Boolean);
  if (lines.length < 2) return [];
  const header = lines[0].split("\t");
  return lines.slice(1).map(line => {
    const values = line.split("\t");
    return Object.fromEntries(header.map((name, i) => [name, Number(values[i])]));
  });
}

// design.out is "key value" pairs over several lines.
function parseDesignOut(text) {
  const row = {};
  const tokens = text.split(/\s+/);
  for (let i = 0; i < tokens.length - 1; i++) {
    if (DESIGN_KEYS.includes(tokens[i])) row[tokens[i]] = Number(tokens[i + 1]);
  }
  return [row];
}

function card(label, value) {
  const item = document.createElement("div");
  item.className = "card";
  const name = document.createElement("div");
  name.textContent = label;
  const number = document.createElement("b");
  number.textContent = value;
  item.append(name, number);
  return item;
}

function showRun() {
  const cards = document.querySelector("#runCards");
  cards.replaceChildren();
  document.querySelector("#runTitle").hidden = !run;
  if (!run) return;
  const aa = run.argv?.indexOf("-aa");
  const matrix = aa >= 0 ? run.argv[aa + 1].split("/").pop() : "?";
  cards.append(
    card("simulator", run.simulator), card("T", run.temperature),
    card("-S", run.steps_per_round), card("-W", run.rounds), card("-seed", run.seed),
    card("-aa", matrix));
}

// Steps between two frames: the run's -frameEvery (LatticeWater), else 1 (a frame per step).
function frameEvery() {
  const at = run?.argv?.indexOf("-frameEvery") ?? -1;
  return at >= 0 ? Number(run.argv[at + 1]) : 1;
}

// The stats row for a frame: frame f is the state after step f x frameEvery, and round r ends at
// step (r + 1) x steps. -1 before the first round ends; the last row without result.json.
function roundOf(frameNumber) {
  const steps = run?.steps_per_round;
  return steps ? Math.min(Math.floor(frameNumber * frameEvery() / steps) - 1, statsRows.length - 1) :
    statsRows.length - 1;
}

// Cext for every frame as bars (above zero the chains touch), with a line at the current frame.
function drawTimeline() {
  const section = document.querySelector("#contactsOverTime");
  section.hidden = frames.length < 2 || !statsRows.length || !("Cext" in statsRows[0]);
  if (section.hidden) return;
  const { width, height } = timeline.getBoundingClientRect();
  const ratio = window.devicePixelRatio || 1;
  timeline.width = Math.round(width * ratio);
  timeline.height = Math.round(height * ratio);
  const g = timeline.getContext("2d");
  g.setTransform(ratio, 0, 0, ratio, 0, 0);
  const cext = frames.map(frame => statsRows[roundOf(frame.number)]?.Cext ?? 0);
  const top = Math.max(1, ...cext);
  const barWidth = width / frames.length;
  g.fillStyle = "#3b82c4";
  cext.forEach((value, i) => {
    const barHeight = value / top * (height - 6);
    g.fillRect(i * barWidth, height - barHeight, Math.max(barWidth, 1), barHeight);
  });
  g.fillStyle = "#e0662f";
  g.fillRect((index + 0.5) * barWidth - 1, 0, 2, height);
  stateLabel.textContent = roundOf(frames[index].number) < 0 ? "" :
    cext[index] > 0 ? `Bound · Cext ${cext[index]}` : "Unbound · Cext 0";
}

function showNumbers(frameNumber) {
  const section = document.querySelector("#numbers");
  section.hidden = !run && !statsRows.length;
  const title = document.querySelector("#statsTitle");
  const cards = document.querySelector("#statsCards");
  cards.replaceChildren();
  if (!statsRows.length) { title.textContent = ""; return; }
  const steps = run?.steps_per_round;
  const round = roundOf(frameNumber);
  if (round < 0) {
    title.textContent = `${statsFile}: no round finished yet`;
    return;
  }
  const row = statsRows[round];
  // without result.json there are no rounds to refer to
  title.textContent = steps ? `${statsFile}: round ${round + 1}/${statsRows.length}` : statsFile;
  for (const key of STAT_KEYS) {
    if (key in row && !Number.isNaN(row[key])) cards.append(card(key, row[key]));
  }
}

function showFrame(value) {
  index = value;
  step.value = index;
  const frame = frames[index];
  status.textContent = frame.number === 0 ? "Step 0 (initial)" :
    `Step ${frame.number * frameEvery()} / ${frames.at(-1).number * frameEvery()}`;
  previous.disabled = index === 0;
  next.disabled = index === frames.length - 1;
  residue.textContent = "";
  showNumbers(frame.number);
  draw();
  drawTimeline();
}

function pause() {
  clearInterval(timer);
  timer = undefined;
  play.textContent = "Play";
}

function showFrames(loaded) {
  bounds = getBounds(loaded);
  frames = loaded;
  zoom = 1;
  step.max = frames.length - 1;
  step.disabled = play.disabled = frames.length < 2;
  legend.replaceChildren();
  const names = [...new Set(frames.flatMap(f => f.residues.map(r => r.aa)))].sort();
  for (const aa of names) {
    const item = document.createElement("span");
    item.className = "chip";
    const dot = document.createElement("i");
    dot.style.background = aaColor(aa);
    item.append(dot, aa);
    legend.append(item);
  }
  // With several chains, follow the last one (the peptide, next to a fixed target)
  const chains = [...new Set(frames[0].residues.map(r => r.chain))].sort((a, b) => a - b);
  centreSelect.replaceChildren(new Option("Whole run", ""), ...chains.map(c => new Option(`Chain ${c}`, c)));
  centreSelect.value = chains.length > 1 ? String(chains.at(-1)) : "";
  showFrame(0);
}

// The one entry point: a list of {name, text}, from the file picker or embedded in the
// page by open-viewer.sh. The file name decides how each file is read.
function loadFiles(files) {
  let loaded = null;
  statsRows = [];
  run = null;
  for (const { name, text } of files) {
    if (name.endsWith(".tsv")) loaded = parseTrace(text);
    else if (name.endsWith(".pdb")) loaded = parsePdb(text);
    else if (name.endsWith(".json")) {
      const parsed = JSON.parse(text);
      run = parsed.replicas ? parsed.replicas[0] : parsed;  // several replicas: show rank 0
    }
    else if (name.endsWith(".out")) { statsRows = parseDesignOut(text); statsFile = name; }
    else if (name.endsWith(".txt")) { statsRows = parseStats(text); statsFile = name; }
    else throw new Error(`Don't know how to read ${name}.`);
  }
  if (!loaded) throw new Error("Include a trajectory (.tsv) or a structure (.pdb).");
  showRun();
  showFrames(loaded);
}

function showError(error) {
  frames = [];
  previous.disabled = next.disabled = step.disabled = play.disabled = true;
  status.textContent = error.message;
  residue.textContent = "";
  legend.replaceChildren();
  document.querySelector("#numbers").hidden = true;
  document.querySelector("#contactsOverTime").hidden = true;
  draw();
}

file.addEventListener("change", async () => {
  const selected = [...file.files];
  if (!selected.length) return;
  pause();
  try {
    const files = await Promise.all(selected.map(async f => ({ name: f.name, text: await f.text() })));
    loadFiles(files);
  } catch (error) {
    showError(error);
  }
});

previous.onclick = () => { pause(); showFrame(index - 1); };
next.onclick = () => { pause(); showFrame(index + 1); };
step.oninput = () => { pause(); showFrame(Number(step.value)); };

// Click or drag on the timeline to go to the frame under the pointer
function showFrameAtTimeline(event) {
  const box = timeline.getBoundingClientRect();
  const frameIndex = Math.floor((event.clientX - box.left) / box.width * frames.length);
  const clampedIndex = Math.max(0, Math.min(frames.length - 1, frameIndex));
  if (clampedIndex !== index) showFrame(clampedIndex);
}
timeline.onpointerdown = event => {
  pause();
  timeline.setPointerCapture(event.pointerId);
  showFrameAtTimeline(event);
};
timeline.onpointermove = event => {
  if (timeline.hasPointerCapture(event.pointerId)) showFrameAtTimeline(event);
};
play.onclick = () => {
  if (timer !== undefined) {
    pause();
    return;
  }
  if (index === frames.length - 1) showFrame(0);
  play.textContent = "Pause";
  timer = setInterval(() => {
    showFrame(index + 1);
    if (index === frames.length - 1) pause();
  }, 400);
};

canvas.onpointerdown = event => {
  drag = [event.clientX, event.clientY];
  canvas.setPointerCapture(event.pointerId);
};
canvas.onlostpointercapture = () => { drag = null; };
canvas.onpointermove = event => {
  if (drag) {
    yaw += (event.clientX - drag[0]) * 0.012;
    pitch = Math.max(-Math.PI / 2, Math.min(Math.PI / 2,
      pitch + (event.clientY - drag[1]) * 0.012));
    drag = [event.clientX, event.clientY];
    draw();
    return;
  }
  const box = canvas.getBoundingClientRect();
  const hit = dots.findLast(({ point }) =>
    Math.hypot(point.x - event.clientX + box.left, point.y - event.clientY + box.top) < 11);
  residue.textContent = hit ? describe(hit) : "";
};
contactsToggle.onchange = () => draw();
centreSelect.onchange = () => draw();

// The hover line: the residue, then what it touches (as found in draw)
function describe({ data, contacts, water }) {
  const partner = ({ data: other }) =>
    `${other.aa} ${other.number}` + (other.chain === data.chain ? "" : ` (chain ${other.chain})`);
  const between = contacts.filter(c => c.data.chain !== data.chain).map(partner);
  const within = contacts.filter(c => c.data.chain === data.chain).map(partner);
  return [
    `Chain ${data.chain} · residue ${data.number} ${data.aa} · r[${data.position.join("][")}]`,
    `${data.state} · spin (${data.spin.join(", ")})`,
    between.length && `interchain contacts: ${between.join(", ")}`,
    within.length && `intra-chain contacts: ${within.join(", ")}`,
    `water sites: ${water}`,
  ].filter(Boolean).join(" · ");
}
canvas.onpointerleave = () => { residue.textContent = ""; };
canvas.addEventListener("wheel", event => {
  if (!frames.length) return;
  event.preventDefault();
  zoom = Math.max(0.3, Math.min(12, zoom * Math.exp(-event.deltaY * 0.002)));
  draw();
}, { passive: false });
new ResizeObserver(draw).observe(canvas);
new ResizeObserver(drawTimeline).observe(timeline);
const embedded = [...document.querySelectorAll("pre[data-name]")]
  .map(pre => ({ name: pre.dataset.name, text: pre.textContent }));
if (embedded.length) {
  try { loadFiles(embedded); } catch (error) { showError(error); }
}
