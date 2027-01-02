"use strict";
// Shows the numbers that Python has calculated, see data.py, and interpolates between the points of the flight.
// The only formula of the model in this file is that of a flyby, between the two marks below.
// Pictures of a place beside the map have the Sun on the left and the way around it upwards.
(() => {
const $ = (id) => document.getElementById(id);
const data = JSON.parse($("data").textContent);
const color = Object.fromEntries(["ink", "soft", "faint", "grid", "paper", "alarm", "sun"].map(
  (name) => [name, getComputedStyle(document.documentElement).getPropertyValue("--" + name).trim()]));
const legColor = (leg) => data.colors[leg % data.colors.length];
const KM_PER_AU = data.au;
const FONT = "system-ui, sans-serif";

const state = { flight: null, arcs: [], day: 0, playing: false, flyby: 0, periapsis: 0, match: 0 };

// ---- Small helpers ---------------------------------------------------------------------------------------------- //

const SVG = new Set(["svg", "path", "circle", "line", "rect", "text", "g", "polygon", "tspan"]);

function make(tag, attributes = {}, ...children) {
  const node = SVG.has(tag) ? document.createElementNS("http://www.w3.org/2000/svg", tag) : document.createElement(tag);
  for (const [name, value] of Object.entries(attributes)) {
    if (name.startsWith("on")) node.addEventListener(name.slice(2), value);
    else if (value !== undefined) node.setAttribute(name, value);
  }
  node.append(...children);
  return node;
}

/** With so many digits after the point, and commas in large numbers. */
function fixed(value, digits = 0) {
  if (value === null || value === undefined) return "–";
  const text = Math.abs(value).toLocaleString("en-US", {
    minimumFractionDigits: digits, maximumFractionDigits: digits });
  return (value < 0 && /[1-9]/.test(text) ? "−" : "") + text;
}

/** With three digits that count, like 0.0123, 1.23, 1,230 or 2.3 × 10⁻⁸. */
function short(value) {
  if (!value) return value === 0 ? "0" : "–";
  const size = Math.abs(value);
  if (size >= 99.95) return fixed(value);
  if (size >= 0.001) return fixed(value, Math.max(0, 2 - Math.floor(Math.log10(size))));
  const power = Math.floor(Math.log10(size));
  const raised = String(power).replace(/./g, (c) => "⁻⁰¹²³⁴⁵⁶⁷⁸⁹"["-0123456789".indexOf(c)]);
  return `${fixed(value / 10 ** power, 1)} × 10${raised}`;
}

const trimmed = (value) => short(value).replace(/(\.\d*?)0+$/, "$1").replace(/\.$/, "");

const MONTHS = "Jan Feb Mar Apr May Jun Jul Aug Sep Oct Nov Dec".split(" ");

function date(day) {
  const when = new Date(state.flight.launch + day * 864e5);
  return `${when.getUTCDate()} ${MONTHS[when.getUTCMonth()]} ${when.getUTCFullYear()}`;
}

const clamp = (value, low, high) => Math.min(Math.max(value, low), high);
const clear = (node) => { node.replaceChildren(); return node; };

/** Round numbers from ``low`` to ``high``, about ``count`` of them. */
function ticks(low, high, count) {
  const width = (high - low) / count || 1;
  const power = 10 ** Math.floor(Math.log10(width));
  const step = [1, 2, 5, 10].map((f) => f * power).find((s) => s >= width * 0.999);
  const all = [];
  for (let i = Math.ceil(low / step - 1e-9); i * step <= high + step * 1e-9; i++) all.push(i * step + 0);  // not -0
  return all;
}

const plain = (value) => String(+value.toPrecision(6)).replace("-", "−");

/** The first of some places [x, y] where a box does not cover another one. Remembers it in ``taken``. */
function freePlace(taken, places, width, height, bounds) {
  const boxes = places.map(([x, y]) => [x, y, x + width, y + height]);
  const inside = (b) => !bounds || (b[0] >= 0 && b[1] >= 0 && b[2] <= bounds[0] && b[3] <= bounds[1]);
  const apart = (a, b) => a[2] < b[0] || b[2] < a[0] || a[3] < b[1] || b[3] < a[1];
  const box = boxes.find((b) => inside(b) && taken.every((t) => apart(b, t)));
  if (box) taken.push(box);
  return box;
}

/** Places for a label around a point. */
function around(x, y, width, height, distance) {
  const d = distance, middle = y - height / 2;
  return [[x + d, middle], [x - d - width, middle], [x - width / 2, y - d - height], [x - width / 2, y + d],
    [x + d, y - d - height], [x + d, y + d], [x - d - width, y - d - height], [x - d - width, y + d],
    [x + 2.5 * d, middle], [x - 2.5 * d - width, middle]];
}

/** Buttons of which one is pressed. */
function tabs(box, names, pressed, choose) {
  clear(box).hidden = names.length < 2;
  names.forEach((name, i) => box.append(
    make("button", { "aria-pressed": i === pressed, onclick: () => choose(i) }, name)));
}

const press = (box, i) => [...box.children].forEach((button, k) => button.setAttribute("aria-pressed", i === k));

function pairs(list, rows) {
  clear(list).append(...rows.map(([name, value]) => make("div", {}, make("dt", {}, name), make("dd", {}, value))));
}

// ---- Formulas as MathML ----------------------------------------------------------------------------------------- //

const i = (name) => `<mi>${name}</mi>`, o = (sign) => `<mo>${sign}</mo>`, n = (number) => `<mn>${number}</mn>`;
const many = (...parts) => `<mrow>${parts.join("")}</mrow>`;
const over = (top, bottom) => `<mfrac>${many(top)}${many(bottom)}</mfrac>`;
const squared = (what) => `<msup>${many(what)}${n(2)}</msup>`;
const sub = (what, index) => `<msub>${i(what)}${index}</msub>`;
const dot = (what) => `<mover>${what}<mo stretchy="false" lspace="0" rspace="0">.</mo></mover>`;
const root = (...parts) => `<msqrt>${parts.join("")}</msqrt>`;
const L = [0, 1, 2, 3].map((k) => sub("λ", n(k)));
const sin = `<mspace width=".2em"/>${i("sin")}<mspace width=".15em"/>`, cos = sin.replace("sin", "cos");
const minus = o("−"), plus = o("+"), equal = o("=");

function math(...parts) {
  const box = document.createElement("span");
  box.innerHTML = `<math displaystyle="true">${parts.join("")}</math>`;  // only the formulas of this file get here
  return box;
}

// ---- The flight at a moment ------------------------------------------------------------------------------------- //

/** Everything about the spacecraft on a day of the flight. ``get`` interpolates a column of data.py. */
function moment(day) {
  let arc = state.arcs[0];
  for (const other of state.arcs) if (other.day[0] <= day + 1e-9) arc = other;
  const days = arc.day;
  let low = 0, high = days.length - 1;
  while (high - low > 1) {
    const middle = (low + high) >> 1;
    if (days[middle] <= day) low = middle; else high = middle;
  }
  const width = days[low + 1] - days[low];
  const share = width > 0 ? clamp((day - days[low]) / width, 0, 1) : 0;
  const get = (name) => {
    const a = arc[name][low], b = arc[name][low + 1];
    if (a === null || b === null) return share < 0.5 ? a : b;
    if (name !== "angle") return a + share * (b - a);
    const turn = b - a - 360 * Math.round((b - a) / 360);  // the short way around
    const angle = a + share * turn;
    return angle - 360 * Math.round(angle / 360);
  };
  return { day, arc, get };
}

function planetAt(planet, day) {
  const last = planet.x.length - 1;
  const at = clamp(day / state.flight.days, 0, 1) * last, k = Math.min(Math.floor(at), last - 1);
  return [planet.x, planet.y].map((list) => list[k] + (at - k) * (list[k + 1] - list[k]));
}

/** The parts of an arc with the engine on or off, as [first, last, on]. */
function parts(arc) {
  const found = [];
  let first = 0;
  for (let k = 1; k <= arc.day.length; k++) {
    if (k === arc.day.length || (arc.thrust[k] > 0) !== (arc.thrust[first] > 0)) {
      found.push([first, Math.min(k, arc.day.length - 1), arc.thrust[first] > 0]);
      first = k;
    }
  }
  return found;
}

// ---- Map -------------------------------------------------------------------------------------------------------- //

const still = $("still"), moving = $("moving");
const map = { width: 0, height: 0, x: 0, y: 0, scale: 1, taken: [], buttons: [], leg: -1, size: 0 };

const onMap = (x, y) => [map.width / 2 + (x - map.x) * map.scale, map.height / 2 - (y - map.y) * map.scale];

/** Show everything up to ``size`` [AU] from the Sun. */
function look(size) {
  Object.assign(map, { x: 0, y: 0, size, scale: Math.min(map.width, map.height) / 2 / size });
  moving.classList.remove("close");
  $("views").querySelectorAll("button").forEach((button) => {
    if (button.dataset.size) button.setAttribute("aria-pressed", +button.dataset.size === size);
  });
  drawStill();
}

function zoom(factor, x = map.width / 2, y = map.height / 2) {
  const largest = Math.min(map.width, map.height) / 2 / state.flight.views[0];
  const scale = clamp(map.scale * factor, largest / 3, largest * 2000), change = 1 / map.scale - 1 / scale;
  map.x += (x - map.width / 2) * change;
  map.y -= (y - map.height / 2) * change;
  map.scale = scale;
  leaveView();
}

function leaveView() {
  map.size = 0;
  moving.classList.add("close");
  $("views").querySelectorAll("button").forEach((button) =>
    button.dataset.size && button.setAttribute("aria-pressed", false));
  drawStill();
}

function sizeMap() {
  const box = $("map").getBoundingClientRect(), ratio = Math.min(window.devicePixelRatio || 1, 2);
  if (!box.width) return;
  const grown = map.width ? Math.min(box.width, box.height) / Math.min(map.width, map.height) : 1;
  Object.assign(map, { width: box.width, height: box.height, scale: map.scale * grown });
  for (const canvas of [still, moving]) {
    canvas.width = Math.round(box.width * ratio);
    canvas.height = Math.round(box.height * ratio);
    canvas.getContext("2d").setTransform(ratio, 0, 0, ratio, 0, 0);
  }
  map.buttons = [...$("views").querySelectorAll("button")].map((button) => {
    const b = button.getBoundingClientRect();
    return [b.left - box.left, b.top - box.top, b.right - box.left, b.bottom - box.top];
  });
  if (map.size) look(map.size); else drawStill();
}

function trace(pen, points) {
  pen.beginPath();
  points.forEach(([x, y], k) => (k ? pen.lineTo(x, y) : pen.moveTo(x, y)));
  pen.stroke();
}

/** What does not move: distances, orbits, the path with the thrust along it, and where the planets are met. */
function drawStill() {
  if (!state.flight || !map.width) return;
  const pen = still.getContext("2d"), { flight } = state, leg = map.leg;
  pen.clearRect(0, 0, map.width, map.height);
  pen.lineJoin = "round";
  const sun = onMap(0, 0), taken = [[sun[0] - 8, sun[1] - 8, sun[0] + 8, sun[1] + 8], ...map.buttons];
  drawPaper(pen, sun);

  pen.strokeStyle = color.faint;
  pen.lineWidth = 1.2;
  for (const planet of Object.values(flight.planets)) trace(pen, planet.orbit.map(([x, y]) => onMap(x, y)));

  const order = state.arcs.slice().sort((a, b) => (a.leg === leg) - (b.leg === leg));
  for (const arc of order) {
    pen.strokeStyle = legColor(arc.leg);
    const points = arc.x.map((x, k) => onMap(x, arc.y[k]));
    pen.globalAlpha = arc.leg === leg ? 0.6 : 0.25;
    drawQuills(pen, arc, points);
    pen.globalAlpha = arc.leg === leg ? 1 : 0.55;
    for (const [first, last, on] of parts(arc)) {
      pen.lineWidth = on ? 3 : 1.6;
      pen.setLineDash(on ? [] : [6, 5]);
      trace(pen, points.slice(first, last + 1));
    }
    pen.setLineDash([]);
  }
  pen.globalAlpha = 1;
  if (!flight.closed) {
    pen.strokeStyle = color.alarm;
    pen.lineWidth = 2.5;
    pen.setLineDash([2, 4]);
    for (const { match } of flight.legs) trace(pen, match.ends.map(([x, y]) => onMap(x, y)));
    pen.setLineDash([]);
  }

  pen.textAlign = "center";
  pen.textBaseline = "middle";
  map.badges = [];
  flight.encounters.forEach((encounter, k) => {
    const [x, y] = onMap(...encounter.position);
    if (x < 0 || y < 0 || x > map.width || y > map.height) return;
    const outward = Math.atan2(y - sun[1], x - sun[0]), turns = [0, 180, 40, -40, 80, -80, 130, -130];
    const places = [20, 32, 46, 60].flatMap((d) => turns.map((turn) => outward + (turn * Math.PI) / 180)
      .map((angle) => [x + d * Math.cos(angle) - 10, y + d * Math.sin(angle) - 10]));
    const box = freePlace(taken, places, 20, 20, [map.width, map.height]) || [...places[0], 0, 0];
    const centre = [box[0] + 10, box[1] + 10];
    pen.strokeStyle = color.ink;
    pen.lineWidth = 1;
    trace(pen, [[x, y], centre]);
    dot2(pen, x, y, 2.5, color.ink);
    dot2(pen, ...centre, 9.5, color.paper, color.ink);
    pen.fillStyle = color.ink;
    pen.font = `600 12px ${FONT}`;
    pen.fillText(k + 1, centre[0], centre[1] + 0.5);
    map.badges.push({ k, places: [centre, [x, y]] });
  });
  map.taken = taken;
  drawMoving();
}

function dot2(pen, x, y, radius, fill, edge, width = 1.2) {
  pen.beginPath();
  pen.arc(x, y, radius, 0, 2 * Math.PI);
  if (fill) { pen.fillStyle = fill; pen.fill(); }
  if (edge) { pen.strokeStyle = edge; pen.lineWidth = width; pen.stroke(); }
}

/** Polar graph paper: the model counts the distance from the Sun and the angle around it. */
function drawPaper(pen, sun) {
  const reach = Math.min(map.width, map.height) / 2 / map.scale;
  const corners = [[0, 0], [map.width, 0], [0, map.height], [map.width, map.height]];
  const furthest = Math.max(...corners.map(([x, y]) => Math.hypot(x - sun[0], y - sun[1]))) / map.scale;
  const step = ticks(0, reach, 4)[1] || reach;
  const inside = sun[0] > 0 && sun[1] > 0 && sun[0] < map.width && sun[1] < map.height;
  const nearest = inside ? 0 : Math.hypot(sun[0] - clamp(sun[0], 0, map.width), sun[1] - clamp(sun[1], 0, map.height));
  pen.strokeStyle = color.grid;
  pen.lineWidth = 1;
  for (let k = 0; k < 12; k++) {
    const angle = (k * Math.PI) / 6, far = furthest * map.scale;
    trace(pen, [[sun[0] + 12 * Math.cos(angle), sun[1] + 12 * Math.sin(angle)],
      [sun[0] + far * Math.cos(angle), sun[1] + far * Math.sin(angle)]]);
  }
  pen.textAlign = "center";
  pen.textBaseline = "middle";
  pen.font = `12px ${FONT}`;
  for (let k = Math.max(1, Math.floor(nearest / map.scale / step)); k * step <= furthest; k++) {
    const radius = k * step * map.scale, y = sun[1] + radius, text = `${plain(k * step)} AU`;
    dot2(pen, ...sun, radius, null, color.grid, 1);
    if (y > 20 && y < map.height - 8 && sun[0] > 30 && sun[0] < map.width - 30) {
      const width = pen.measureText(text).width + 8;
      pen.fillStyle = color.paper;
      pen.fillRect(sun[0] - width / 2, y - 8, width, 16);
      pen.fillStyle = color.soft;
      pen.fillText(text, sun[0], y);
    }
  }
}

/** Thin strokes along the path that show where the engine pushes, and how hard. */
function drawQuills(pen, arc, points) {
  const strongest = state.flight.strongest;
  if (!strongest) return;
  let gone = 8;
  pen.lineWidth = 1;
  pen.beginPath();
  for (let k = 1; k < points.length; k++) {
    const [x, y] = points[k];
    gone += Math.hypot(x - points[k - 1][0], y - points[k - 1][1]);
    if (gone < 9 || !(arc.thrust[k] > 0)) continue;
    gone = 0;
    if (x < -40 || y < -40 || x > map.width + 40 || y > map.height + 40) continue;
    const length = (26 * arc.thrust[k]) / strongest;
    pen.moveTo(x, y);
    pen.lineTo(x + length * arc.push_x[k], y - length * arc.push_y[k]);
  }
  pen.stroke();
}

/** What moves: the planets, the spacecraft and its thrust. */
function drawMoving() {
  if (!state.flight || !map.width) return;
  const now = moment(state.day), pen = moving.getContext("2d");
  if (now.arc.leg !== map.leg) { map.leg = now.arc.leg; drawStill(); return; }
  pen.clearRect(0, 0, map.width, map.height);
  dot2(pen, ...onMap(0, 0), 7, color.sun, "#b08d00", 1);

  const [x, y] = onMap(now.get("x"), now.get("y")), taken = [...map.taken, [x - 12, y - 12, x + 12, y + 12]];
  const thrust = now.get("thrust"), on = thrust > 0, length = on ? 9 + (46 * thrust) / state.flight.strongest : 0;
  const size = Math.hypot(now.get("push_x"), now.get("push_y")) || 1;
  const tip = [x + (length * now.get("push_x")) / size, y - (length * now.get("push_y")) / size];
  for (let k = 1; on && k <= 6; k++) {  // no names on the arrow
    const [a, b] = [x + ((tip[0] - x) * k) / 6, y + ((tip[1] - y) * k) / 6];
    taken.push([a - 5, b - 5, a + 5, b + 5]);
  }
  pen.font = `13px ${FONT}`;
  pen.textBaseline = "middle";
  pen.textAlign = "left";
  for (const [name, planet] of Object.entries(state.flight.planets)) {
    const place = onMap(...planetAt(planet, state.day));
    dot2(pen, ...place, 5, color.soft, color.paper, 1.5);
    const width = pen.measureText(name).width;
    const box = freePlace(taken, around(...place, width, 15, 10), width, 15, [map.width, map.height]);
    if (!box) continue;
    pen.strokeStyle = color.paper;
    pen.lineWidth = 4;
    pen.strokeText(name, box[0], box[1] + 8);
    pen.fillStyle = color.ink;
    pen.fillText(name, box[0], box[1] + 8);
  }

  if (on) arrow(pen, x, y, ...tip, color.ink);
  dot2(pen, x, y, 7, color.paper, color.ink, 2);
  if (on) dot2(pen, x, y, 3.8, legColor(now.arc.leg));
}

function arrow(pen, x1, y1, x2, y2, ink) {
  const length = Math.hypot(x2 - x1, y2 - y1) || 1, a = (x2 - x1) / length, b = (y2 - y1) / length;
  pen.strokeStyle = pen.fillStyle = ink;
  pen.lineWidth = 2.5;
  trace(pen, [[x1, y1], [x2 - 7 * a, y2 - 7 * b]]);
  pen.beginPath();
  pen.moveTo(x2, y2);
  pen.lineTo(x2 - 10 * a + 5 * b, y2 - 10 * b - 5 * a);
  pen.lineTo(x2 - 10 * a - 5 * b, y2 - 10 * b + 5 * a);
  pen.fill();
}

function prepareMap() {
  const pointers = new Map();
  let travelled = 0, hint;
  const place = (event) => {
    const box = moving.getBoundingClientRect();
    return [event.clientX - box.left, event.clientY - box.top];
  };
  const spread = () => {
    const [a, b] = [...pointers.values()];
    return { size: Math.hypot(a[0] - b[0], a[1] - b[1]), x: (a[0] + b[0]) / 2, y: (a[1] + b[1]) / 2 };
  };
  moving.addEventListener("pointerdown", (event) => {
    moving.setPointerCapture(event.pointerId);
    pointers.set(event.pointerId, place(event));
    if (pointers.size === 1) travelled = 0;
  });
  moving.addEventListener("pointermove", (event) => {
    if (!pointers.has(event.pointerId)) return;
    const before = pointers.get(event.pointerId), now = place(event);
    if (pointers.size === 2) {
      const old = spread();
      pointers.set(event.pointerId, now);
      const next = spread();
      map.x -= (next.x - old.x) / map.scale;
      map.y += (next.y - old.y) / map.scale;
      travelled = 99;
      zoom(next.size / (old.size || 1), next.x, next.y);
      return;
    }
    travelled += Math.hypot(now[0] - before[0], now[1] - before[1]);
    if (travelled < 5) return;
    pointers.set(event.pointerId, now);
    moving.classList.add("moved");
    map.x -= (now[0] - before[0]) / map.scale;
    map.y += (now[1] - before[1]) / map.scale;
    leaveView();
  });
  const release = (event) => {
    if (pointers.size === 1 && travelled < 5 && event.type === "pointerup") pick(place(event));
    pointers.delete(event.pointerId);
    moving.classList.remove("moved");
  };
  moving.addEventListener("pointerup", release);
  moving.addEventListener("pointercancel", release);
  moving.addEventListener("wheel", (event) => {
    if (!event.ctrlKey && !event.metaKey) {  // that scrolls the page
      $("hint").hidden = false;
      clearTimeout(hint);
      hint = setTimeout(() => { $("hint").hidden = true; }, 1200);
      return;
    }
    event.preventDefault();
    zoom(Math.exp(clamp(-event.deltaY, -60, 60) * 0.006), ...place(event));
  }, { passive: false });
}

/** A click on the map: go to the planet with that number, or to the closest point of the path. */
function pick([x, y]) {
  const near = (places, distance) => places.some((p) => Math.hypot(p[0] - x, p[1] - y) < distance);
  const badge = map.badges.find((b) => near(b.places, 14));
  if (badge) { visit(badge.k); return; }
  let best = [18, null];
  for (const arc of state.arcs) {
    arc.x.forEach((value, k) => {
      const place = onMap(value, arc.y[k]), distance = Math.hypot(place[0] - x, place[1] - y);
      if (distance < best[0]) best = [distance, arc.day[k]];
    });
  }
  if (best[1] !== null) go(best[1]);
}

/** Go to the day of an encounter, and show the flyby if it is one. */
function visit(k) {
  go(state.flight.encounters[k].day);
  const flyby = state.flight.flybys.findIndex((f) => f.number === k + 1);
  if (flyby < 0) return;
  chooseFlyby(flyby);
  const calm = matchMedia("(prefers-reduced-motion: reduce)").matches;
  $("flybys").scrollIntoView({ behavior: calm ? "auto" : "smooth" });
}

function buildMapButtons() {
  const box = clear($("views")), views = state.flight.views;
  const sizes = make("div"), zooms = make("div");
  box.append(sizes, zooms);
  views.forEach((size, k) => sizes.append(make("button", { "data-size": size, "aria-pressed": k === 0,
    onclick: () => look(size) }, k ? "Inner planets" : views.length > 1 ? "All planets" : "Whole flight")));
  zooms.append(make("button", { "aria-label": "Zoom in", onclick: () => zoom(1.5) }, "+"),
    make("button", { "aria-label": "Zoom out", onclick: () => zoom(1 / 1.5) }, "−"));
}

function buildKey() {
  const line = (more) => make("svg", { viewBox: "0 0 34 12" },
    make("path", { d: "M1 6H33", stroke: color.soft, ...more }));
  const quills = make("svg", { viewBox: "0 0 34 12" },
    make("path", { d: "M1 11H33", stroke: color.soft, "stroke-width": 3 }),
    make("path", { d: "M4 10l4-9M12 10l4-9M20 10l4-9M28 10l4-9", stroke: color.soft }));
  const items = [[quills, "engine on, with the direction and strength of the thrust"]];
  if (state.arcs.some((arc) => arc.thrust.some((t) => !(t > 0))))
    items.push([line({ "stroke-width": 1.6, "stroke-dasharray": "6 5" }), "coasting"]);
  if (!state.flight.closed)
    items.push([line({ stroke: color.alarm, "stroke-width": 2.5, "stroke-dasharray": "2 4" }), "gap between the arcs"]);
  clear($("key")).append(...items.map(([icon, words]) => make("span", {}, icon, words)),
    make("span", {}, "Seen from the north. Sun, planets and spacecraft are not to scale."));
}

// ---- Numbers of the moment -------------------------------------------------------------------------------------- //

const NUMBERS = [
  ["Date", (now) => date(now.day)],
  ["Day of the flight", (now) => `${fixed(now.day)} of ${fixed(state.flight.days)}`],
  ["Leg", (now) => `${data.bodies[now.arc.leg]} to ${data.bodies[now.arc.leg + 1]}`],
  ["Distance from the Sun", (now) => `${fixed(now.get("radius"), 3)} AU`],
  ["Speed", (now) => `${fixed(now.get("speed"), 2)} km/s`],
  ["Mass", (now) => `${fixed(now.get("mass"), 1)} kg`],
  ["Thrust", (now) => (now.get("thrust") > 0 ? `${fixed(now.get("thrust"), 3)} N` : "off, coasting")],
  ["Thrust angle", (now) => (now.get("thrust") > 0 ? `${fixed(now.get("angle"), 1)}°` : "–")],
];
let cells = [];

function buildNumbers() {
  cells = NUMBERS.map(() => make("dd"));
  clear($("numbers")).append(...NUMBERS.flatMap(([name], k) => [make("dt", {}, name), cells[k]]));
}

/** An arrow in an SVG picture, from [x1, y1] to [x2, y2]. */
function svgArrow(x1, y1, x2, y2, stroke, width = 2.2) {
  const length = Math.hypot(x2 - x1, y2 - y1);
  if (length < 0.5) return make("g");
  const a = (x2 - x1) / length, b = (y2 - y1) / length, head = Math.min(9, length);
  const tip = `${x2},${y2} ${x2 - head * a + 0.45 * head * b},${y2 - head * b - 0.45 * head * a} ` +
    `${x2 - head * a - 0.45 * head * b},${y2 - head * b + 0.45 * head * a}`;
  return make("g", {}, make("path", { d: `M${x1} ${y1}L${x2 - 0.7 * head * a} ${y2 - 0.7 * head * b}`, stroke,
    "stroke-width": width }), make("polygon", { points: tip, fill: stroke }));
}

const label = (x, y, text, more = {}) => make("text", { x, y, ...more }, text);

/** The directions of the flight and of the thrust. Up is along the orbit, where the angle of the thrust is 0. */
function drawDial(now) {
  const x = 100, y = 88, radius = 62, u = now.get("outward"), v = now.get("onward"), speed = Math.hypot(u, v) || 1;
  const box = clear($("dial")), thrust = now.get("thrust");
  box.append(make("circle", { cx: x, cy: y, r: radius, stroke: color.faint }),
    make("path", { d: `M${x} ${y - radius}V${y + radius}M${x - radius} ${y}H${x + radius}`, stroke: color.grid }),
    label(x, 14, "0°, along the orbit", { "text-anchor": "middle" }),
    label(x + radius + 5, y + 4, "90°"), label(x - radius - 5, y + 4, "−90°", { "text-anchor": "end" }),
    label(x, 172, "Sun on the left", { "text-anchor": "middle" }),
    svgArrow(x, y, x + (radius * u) / speed, y - (radius * v) / speed, color.faint, 3));
  if (thrust > 0) {
    const phi = (now.get("angle") * Math.PI) / 180, length = 12 + ((radius - 12) * thrust) / state.flight.strongest;
    box.append(svgArrow(x, y, x + length * Math.sin(phi), y - length * Math.cos(phi), legColor(now.arc.leg), 3.5));
  }
  box.append(make("circle", { cx: x, cy: y, r: 5, fill: color.paper, stroke: color.ink, "stroke-width": 1.8 }));
}

function buildRoute() {
  const { flight } = state, rows = [];
  flight.encounters.forEach((encounter, k) => {
    rows.push(make("li", {}, make("button", { onclick: () => visit(k),
      title: encounter.kind === "flyby" ? "Go there and show the flyby" : "Go there" },
    make("em", {}, String(k + 1)), make("b", {}, encounter.body), make("span", {}, date(encounter.day)))));
    const leg = flight.legs[k];
    if (leg) rows.push(make("li", { class: "leg" }, make("i", { style: `background:${legColor(k)}` }),
      `${fixed(leg.end - leg.start)} days, ${fixed(leg.masses[0] - leg.masses[1])} kg of propellant`));
  });
  clear($("route")).append(...rows);
}

// ---- Time histories --------------------------------------------------------------------------------------------- //

const HISTORIES = [
  ["radius", "Distance from the Sun", "AU", 2],
  ["speed", "Speed", "km/s", 1],
  ["mass", "Mass", "kg", 0],
  ["thrust", "Thrust", "N", 3],
  ["angle", "Thrust angle", "°", 0],
];
const chart = { left: 0, right: 0, cursor: null, values: [] };

function buildHistories() {
  const svg = clear($("histories")), width = svg.getBoundingClientRect().width || 900, wide = width > 640;
  const { flight, arcs } = state, row = wide ? 84 : 92, gap = wide ? 16 : 34, top = wide ? 10 : 26, bottom = 24;
  const height = top + HISTORIES.length * (row + gap) - gap + bottom;
  Object.assign(chart, { left: wide ? 232 : 54, right: width - 12, values: [] });
  svg.setAttribute("height", height);
  svg.setAttribute("viewBox", `0 0 ${width} ${height}`);
  const across = (day) => chart.left + ((chart.right - chart.left) * day) / flight.days;
  const end = height - bottom;

  for (const [day, text] of dateTicks(flight, wide ? 8 : 4))
    svg.append(make("path", { d: `M${across(day)} ${end}v5`, stroke: color.soft }),
      label(clamp(across(day), chart.left + 14, chart.right - 16), end + 18, text, { "text-anchor": "middle" }));
  for (const { day } of flight.encounters)
    svg.append(make("path", { d: `M${across(day)} ${top}V${end}`, stroke: color.faint, "stroke-dasharray": "3 3" }));

  HISTORIES.forEach(([name, title, unit, digits], k) => {
    const y0 = top + k * (row + gap), all = arcs.flatMap((arc) => arc[name]).filter((v) => v !== null);
    const limits = arcs.flatMap((arc) => arc.available);
    let low = all.reduce((a, b) => Math.min(a, b), Infinity), high = all.reduce((a, b) => Math.max(a, b), -Infinity);
    if (name === "angle") [low, high] = [-180, 180];
    if (name === "thrust") [low, high] = [0, limits.reduce((a, b) => Math.max(a, b), 0) * 1.08 || 1];
    if (name === "mass" || name === "radius") low = 0;
    if (high <= low) [low, high] = [low - 1, high + 1];
    const margin = name === "speed" ? 0.06 * (high - low) : 0;
    low = Math.max(low - margin, name === "speed" ? 0 : -Infinity);
    high += name === "mass" || name === "radius" || name === "speed" ? 0.06 * (high - low) : 0;
    const up = (value) => y0 + row - (row * (value - low)) / (high - low);
    const marks = name === "angle" ? [-90, 0, 90] : ticks(low, high, 3);
    for (const value of marks)
      svg.append(make("path", { d: `M${chart.left} ${up(value)}H${chart.right}`, stroke: color.grid }),
        label(chart.left - 7, up(value) + 4, value.toLocaleString("en-US").replace("-", "−"),
          { "text-anchor": "end" }));
    const value = label(0, wide ? y0 + 42 : y0 - 9, "", { class: "strong",
      ...(wide ? {} : { x: chart.right, "text-anchor": "end" }) });
    value.style.fontSize = wide ? "17px" : "13px";
    svg.append(label(0, wide ? y0 + 20 : y0 - 9, title), value);
    chart.values.push([value, name, unit, digits]);
    for (const arc of arcs) {
      if (name === "thrust") svg.append(curve(arc, "available", across, up, color.faint, 1.2));
      svg.append(curve(arc, name, across, up, legColor(arc.leg), 2));
    }
  });
  chart.cursor = make("path", { d: `M0 ${top - 4}V${end}`, stroke: color.ink, "stroke-width": 1.5 });
  svg.append(chart.cursor);
  showTime();
}

/** A line through a column of an arc. It stops where there is no number, and where an angle jumps from 180 to -180. */
function curve(arc, name, across, up, stroke, width) {
  let path = "", before = null;
  arc[name].forEach((value, k) => {
    if (value !== null) {
      const jump = before === null || (name === "angle" && Math.abs(value - before) > 180);
      path += `${jump ? "M" : "L"}${across(arc.day[k]).toFixed(1)} ${up(value).toFixed(1)}`;
    }
    before = value;
  });
  return make("path", { d: path, stroke, "stroke-width": width, "stroke-linejoin": "round" });
}

/** First days of months or years as [day of the flight, text], not more than ``most``. */
function dateTicks(flight, most) {
  const start = new Date(flight.launch), first = start.getUTCFullYear() * 12 + start.getUTCMonth();
  for (const step of [1, 2, 3, 6, 12, 24, 60, 120, 240]) {
    const found = [];
    for (let month = Math.ceil(first / step) * step; ; month += step) {
      const day = (Date.UTC(Math.floor(month / 12), month % 12, 1) - flight.launch) / 864e5;
      if (day > flight.days) break;
      const year = Math.floor(month / 12);
      if (day >= 0) found.push([day, step >= 12 ? String(year) : `${MONTHS[month % 12]} ${year}`]);
    }
    if (found.length <= most) return found;
  }
  return [];
}

// ---- Equations of motion ---------------------------------------------------------------------------------------- //

const km = (now, name) => `${fixed(now.get(name), 2)}\u00a0km/s`;
const square = (text) => [`(${text})`, make("sup", {}, "2")];
const au = (now) => `${fixed(now.get("radius"), 3)}\u00a0AU`;
const push = (now, way) => (now.get("thrust") > 0
  ? [`${short(now.get("thrust"))}\u00a0N / ${fixed(now.get("mass"))}\u00a0kg × ` +
    `${way}\u00a0${fixed(now.get("angle"), 1)}°`]
  : ["the engine is off"]);

// Formula, rows with [name of the column, formula of the term, words, its numbers, engine?], and the sum
const ACCELERATIONS = [
  {
    title: "Away from the Sun",
    formula: [dot(i("u")), equal, over(squared(i("v")), i("r")), minus, over(i("μ"), squared(i("r"))), plus,
      over(i("T"), i("m")), sin, i("φ")],
    rows: [
      ["turning", [over(squared(i("v")), i("r"))], "going around the Sun",
        (p) => [...square(km(p, "onward")), " / ", au(p)]],
      ["pull", [minus, over(i("μ"), squared(i("r")))], "pull of the Sun", (p) => ["−μ / ", ...square(au(p))]],
      ["push_out", [over(i("T"), i("m")), sin, i("φ")], "engine", (p) => push(p, "sin"), true],
    ],
    sum: ["outward_rate", [dot(i("u"))]],
  },
  {
    title: "Along the orbit",
    formula: [dot(i("v")), equal, minus, over(many(i("u"), i("v")), i("r")), plus, over(i("T"), i("m")), cos, i("φ")],
    rows: [
      ["mixing", [minus, over(many(i("u"), i("v")), i("r"))], "moving in or out",
        (p) => [`−(${km(p, "outward")} × ${km(p, "onward")}) / ${au(p)}`]],
      ["push_ahead", [over(i("T"), i("m")), cos, i("φ")], "engine", (p) => push(p, "cos"), true],
    ],
    sum: ["onward_rate", [dot(i("v"))]],
  },
];
const COSTATES = [
  {
    formula: [dot(L[1]), equal, minus, L[3], plus, over(i("v"), i("r")), L[2]],
    rows: [["first_third", [minus, L[3]]], ["first_second", [over(i("v"), i("r")), L[2]]]],
    sum: ["first_rate", [dot(L[1])]],
  },
  {
    formula: [dot(L[2]), equal, over(many(minus, n(2), i("v"), L[1], plus, i("u"), L[2]), i("r"))],
    rows: [["second_first", [minus, over(many(n(2), i("v"), L[1]), i("r"))]],
      ["second_second", [over(many(i("u"), L[2]), i("r"))]]],
    sum: ["second_rate", [dot(L[2])]],
  },
  {
    formula: [dot(L[3]), equal, over(many(squared(i("v")), L[1], minus, i("u"), i("v"), L[2]), squared(i("r"))), minus,
      over(many(n(2), i("μ")), `<msup>${i("r")}${n(3)}</msup>`), L[1]],
    rows: [["third_first", [over(many(squared(i("v")), L[1]), squared(i("r")))]],
      ["third_second", [minus, over(many(i("u"), i("v"), L[2]), squared(i("r")))]],
      ["third_pull", [minus, over(many(n(2), i("μ"), L[1]), `<msup>${i("r")}${n(3)}</msup>`)]]],
    sum: ["third_rate", [dot(L[3])]],
  },
];
let equations = [], simple = [], steering = null;

/** A table with a row for each term, and the sum. Returns the box and what has to change with the time. */
function equation({ title, formula, rows, sum }, unit) {
  const live = { rows: [], unit };
  const row = (name, symbol, words, numbers, engine) => {
    const value = make("td", { class: "value" }), bar = make("i", engine ? { class: "engine" } : {});
    const text = make("td", {});
    live.rows.push({ name, numbers, value, bar, text });
    return make("tr", numbers === "sum" ? { class: "sum" } : {},
      make("th", { scope: "row" }, math(...symbol), ...(words ? [make("small", {}, words)] : [])),
      ...(title ? [text] : []), value, make("td", { class: "bar" }, make("div", {}, bar)));
  };
  const box = make("div", {}, ...(title ? [make("b", {}, title)] : []),
    make("div", { class: "equation" }, math(...formula)),
    make("table", { class: "terms" }, make("tbody", {}, ...rows.map((r) => row(...r)), row(...sum, "", "sum"))));
  return [box, live];
}

function buildEquations() {
  const built = ACCELERATIONS.map((e) => equation(e, "mm/s²"));
  equations = built.map(([, live]) => live);
  clear($("accelerations")).append(...built.map(([box]) => box));

  simple = [
    [[dot(i("r")), equal, i("u")], "distance from the Sun", (now) => `${fixed(now.get("outward"), 2)} km/s`],
    [[dot(i("θ")), equal, over(i("v"), i("r"))], "angle around the Sun",
      (now) => `${fixed(now.get("angle_rate"), 3)}° per day`],
    [[dot(i("m")), equal, minus, `<msub>${dot(i("m"))}${i("p")}</msub>`], "mass",
      (now) => `${fixed(-now.get("flow"), 3)} kg per day`],
  ].map(([symbol, words, text]) => ({ symbol, words, text, node: make("dd", {}) }));
  clear($("rates")).append(make("b", {}, "The rest of the state"),
    make("dl", { class: "row" },
      ...simple.map((s) => make("div", {}, make("dt", {}, s.words), math(...s.symbol), s.node))));

  const box = clear($("steering"));
  steering = null;
  box.append(make("b", {}, "What steers the engine"));
  clear($("costates"));
  if (data.steering === "segments") {
    box.append(make("p", {}, math(i("T")), " and ", math(i("φ")), " stay the same during each segment of a leg. ",
      "The search has chosen them: this is a direct method."));
    return;
  }
  const length = root(`<msubsup>${i("λ")}${n(1)}${n(2)}</msubsup>`, plus, `<msubsup>${i("λ")}${n(2)}${n(2)}</msubsup>`);
  const costates = COSTATES.map((e) => equation(e, ""));
  steering = { text: make("p", {}), equations: costates.map(([, live]) => live) };
  box.append(
    make("p", {}, "The engine never stops here. Its angle follows from three costates, which change with equations " +
    "of their own: this is an indirect method. The search only chooses their values at the start of each arc."),
  make("div", { class: "equation" }, math(sin, i("φ"), equal, over(many(minus, L[1]), length), o(","),
    `<mspace width="1.6em"/>`, cos, i("φ"), equal, over(many(minus, L[2]), length))), steering.text);
  $("costates").append(make("details", {}, make("summary", {}, "How the costates change"),
    make("p", { class: "soft" }, `Per time unit of ${data.time_unit} days, with distances in units of 1 AU.` +
      (data.limited ? " The equations limit every costate to the range from −1 to 1." : "")),
    make("div", { class: "pair" }, ...costates.map(([table]) => table))));
}

function showEquations(now) {
  $("accelerations").style.setProperty("--now", legColor(now.arc.leg));
  showTerms(equations, now);
  for (const { node, text } of simple) node.textContent = text(now);
  const weaker = now.get("weaker");
  $("weaker").textContent = weaker === null ? "The engine is off. Only the Sun acts on the spacecraft."
    : `At this moment the Sun pulls ${short(weaker)} times as hard as the engine pushes.`;
  if (!steering) return;
  steering.text.textContent = `Now: λ₁ = ${short(now.get("first"))}, λ₂ = ${short(now.get("second"))}, ` +
    `λ₃ = ${short(now.get("third"))}, φ = ${fixed(now.get("angle"), 1)}°`;
  showTerms(steering.equations, now);
}

/** Fill in the terms. All bars of these equations have the same scale. */
function showTerms(list, now) {
  const largest = Math.max(...list.flatMap(({ rows }) => rows.map((row) => Math.abs(now.get(row.name))))) || 1;
  for (const { rows, unit } of list) {
    for (const { name, numbers, value, bar, text } of rows) {
      const size = now.get(name);
      value.textContent = `${unit ? fixed(size, 3) : short(size)}${unit ? " " + unit : ""}`;
      bar.style.transform = `scaleX(${(size / largest).toFixed(4)})`;
      if (typeof numbers === "function") text.replaceChildren(...numbers(now));
    }
  }
}

// ---- Flybys ----------------------------------------------------------------------------------------------------- //

// >>> The flyby, as solvers/flyby.py calculates it
function passPlanet(flyby, periapsis) {
  const eccentricity = 1 + (periapsis * flyby.v_infinity ** 2) / flyby.mu;
  const turn = Math.hypot(...flyby.left) ? 2 * Math.asin(1 / eccentricity) : 0;  // it may have no way to turn to
  const after = flyby.before.map((part, k) => Math.cos(turn) * part +
    Math.sin(turn) * flyby.v_infinity * flyby.left[k]);
  const around = after.map((part, k) => part + flyby.planet[k]);
  return { eccentricity, turn: (turn * 180) / Math.PI, after, speed: Math.hypot(...around) };
}
// <<<

function chooseFlyby(k) {
  const flyby = state.flight.flybys[k];
  $("flybys").hidden = !flyby;
  if (!flyby) return;
  state.flyby = k;
  press($("flyby-tabs"), k);
  setPeriapsis(flyby.periapsis);
}

/** The slider goes from the lowest distance to the sphere of influence in equal factors. */
function setPeriapsis(periapsis, moveSlider = true) {
  const flyby = state.flight.flybys[state.flyby], range = Math.log(flyby.sphere / flyby.lowest);
  state.periapsis = periapsis;
  if (moveSlider) $("periapsis").value = (1000 * Math.log(periapsis / flyby.lowest)) / range;
  drawFlyby();
}

function drawFlyby() {
  const flyby = state.flight.flybys[state.flyby], now = passPlanet(flyby, state.periapsis);
  const flown = Math.abs(state.periapsis / flyby.periapsis - 1) < 1e-6, leg = flyby.number - 2;
  $("periapsis").setAttribute("aria-valuetext",
    `${fixed(state.periapsis - flyby.planet_radius)} km above ${flyby.body}`);
  $("as-flown").disabled = flown;
  clear($("what-if")).append(make("b", {}, `${fixed(state.periapsis - flyby.planet_radius)} km above ${flyby.body}. `),
    flown ? "This is what the flight does. Move the slider to see other flybys."
      : "A what-if: it changes this flyby only. The flight on the map stays as it is, and would miss its next planet.");
  drawHyperbola(flyby, now, leg);
  drawTriangle(flyby, now, leg);
  drawTurns(flyby, now);
  clear($("turn-formula")).append(math(i("δ"), equal, n(2), sin.replace("sin", "arcsin"), over(n(1), many(n(1), plus,
    over(many(sub("r", i("p")), `<msubsup>${i("v")}${i("∞")}${n(2)}</msubsup>`), sub("μ", `<mtext>planet</mtext>`))))),
  ` = 2 arcsin ( 1 / ${fixed(now.eccentricity, 4)} ) = ${fixed(now.turn, 2)}°`);
  const change = now.speed - flyby.speed_before;
  pairs($("flyby-numbers"), [
    ["Distance from the center, rₚ", `${fixed(state.periapsis)} km`],
    ["Speed seen from the planet, v∞", `${fixed(flyby.v_infinity, 3)} km/s`],
    ["Gravity of the planet, μ", `${fixed(flyby.mu)} km³/s²`],
    ["Turn, δ", `${fixed(now.turn, 2)}°`],
    ["Speed around the Sun before", `${fixed(flyby.speed_before, 3)} km/s`],
    ["Speed around the Sun after", `${fixed(now.speed, 3)} km/s (${change < 0 ? "" : "+"}${fixed(change, 3)})`],
  ]);
}

const unit2 = ([x, y]) => { const size = Math.hypot(x, y) || 1; return [x / size, y / size]; };

/** The path around the planet, in distances of the closest approach. */
function drawHyperbola(flyby, now, leg) {
  const svg = clear($("hyperbola")), middle = 160, scale = 46, e = now.eccentricity;
  const into = unit2(flyby.before), out = unit2(now.after), at = ([x, y]) => [middle + scale * x, middle - scale * y];
  const nearest = unit2([into[0] - out[0], into[1] - out[1]]), along = unit2([into[0] + out[0], into[1] + out[1]]);
  const reach = 5.2, furthest = Math.acos(clamp(((1 + e) / reach - 1) / e, -1, 1)), halves = [[], []];
  for (let k = -60; k <= 60; k++) {
    const angle = (k / 60) * furthest, distance = (1 + e) / (1 + e * Math.cos(angle));
    const point = at([0, 1].map((c) => distance * (Math.cos(angle) * nearest[c] + Math.sin(angle) * along[c])));
    if (k <= 0) halves[0].push(point);
    if (k >= 0) halves[1].push(point);
  }
  const line = (points) => "M" + points.map(([x, y]) => `${x.toFixed(1)} ${y.toFixed(1)}`).join("L");
  const size = Math.max((scale * flyby.planet_radius) / state.periapsis, 2), start = at(nearest);
  const ahead = [start[0] + 300 * into[0], start[1] - 300 * into[1]];
  svg.append(make("path", { d: `M0 ${middle}H320`, stroke: color.grid }),
    make("circle", { cx: middle, cy: middle, r: size, fill: color.soft }),
    make("path", { d: line([start, ahead]), stroke: color.faint, "stroke-dasharray": "4 4", "stroke-width": 1.5 }),
    make("path", { d: line(halves[0]), stroke: legColor(leg), "stroke-width": 3 }),
    make("path", { d: line(halves[1]), stroke: legColor(leg + 1), "stroke-width": 3 }));
  // An arrow on each half, and the distance of the closest approach
  halves.forEach((points, side) => {
    const inside = points.filter(([x, y]) => x > 26 && y > 26 && x < 294 && y < 294), way = side ? out : into;
    const [x, y] = inside[side ? inside.length - 1 : 0] || start;
    svg.append(svgArrow(x - 9 * way[0], y + 9 * way[1], x + 9 * way[0], y - 9 * way[1], legColor(leg + side), 3));
  });
  const taken = [...halves.flat(), start].map(([x, y]) => [x - 7, y - 7, x + 7, y + 7]);
  taken.push([middle - size, middle - size, middle + size, middle + size]);
  place(svg, taken, flyby.body, [middle, middle], size + 8, "strong");
  place(svg, taken, "δ = " + fixed(now.turn, 1) + "°", start, 14, "strong");
  svg.append(label(6, middle - 6, "to the Sun"));
}

/** Write a text close to a point where it covers nothing. */
function place(svg, taken, text, [x, y], distance, kind) {
  const width = 7.2 * text.length, height = 15;
  const places = [distance, distance * 2, distance * 3].flatMap((d) => around(x, y, width, height, d));
  const box = freePlace(taken, places, width, height, [320, 320]);
  if (box) svg.append(label(box[0], box[1] + 12, text, kind ? { class: kind } : {}));
}

/** Planet, v infinity and the sum of both, before and after. */
function drawTriangle(flyby, now, leg) {
  const svg = clear($("triangle")), planet = flyby.planet, speed = flyby.v_infinity;
  const tip = (v) => [planet[0] + v[0], planet[1] + v[1]], ends = [tip(flyby.before), tip(now.after)];
  const low = [Math.min(0, planet[0] - speed), Math.min(0, planet[1] - speed)];
  const high = [Math.max(0, planet[0] + speed), Math.max(0, planet[1] + speed)];
  const whole = Math.min(280 / (high[0] - low[0]), 280 / (high[1] - low[1])), close = 70 / (speed || 1);
  const cut = close > whole, scale = Math.max(whole, close);  // a small circle is drawn larger, without the other end
  const middle = cut ? [planet[0], planet[1] - 55 / scale] : [(low[0] + high[0]) / 2, (low[1] + high[1]) / 2];
  const at = ([x, y]) => [160 + scale * (x - middle[0]), 160 - scale * (y - middle[1])];
  $("triangle-text").textContent = "The velocities [km/s]. Every turn ends on the dashed circle." +
    (cut ? " The long arrows begin below the picture, at zero." : "");
  const sun = at([0, 0]), centre = at(planet), [before, after] = ends.map(at);
  svg.append(make("circle", { cx: centre[0], cy: centre[1], r: scale * speed,
    stroke: color.faint, "stroke-dasharray": "4 4" }),
    svgArrow(...sun, ...centre, color.soft, 2),
    svgArrow(...sun, ...before, legColor(leg), 2.6), svgArrow(...sun, ...after, legColor(leg + 1), 2.6),
    svgArrow(...centre, ...before, legColor(leg), 1.6), svgArrow(...centre, ...after, legColor(leg + 1), 1.6));
  const taken = [];
  const block = (a, b) => { for (let k = 0; k <= 90; k++) {
    const share = k / 90, x = a[0] + (b[0] - a[0]) * share, y = a[1] + (b[1] - a[1]) * share;
    taken.push([x - 3, y - 3, x + 3, y + 3]);
  } };
  [[sun, centre], [sun, before], [sun, after], [centre, before], [centre, after]].forEach((ab) => block(...ab));
  const halfway = (a, b) => [(a[0] + b[0]) / 2, (a[1] + b[1]) / 2];
  const along = cut
    ? [centre[0] + ((sun[0] - centre[0]) * (300 - centre[1])) / (sun[1] - centre[1]), 290] : halfway(sun, centre);
  place(svg, taken, `before ${fixed(flyby.speed_before, 1)}`, before, 9, "strong");
  place(svg, taken, `after ${fixed(now.speed, 1)}`, after, 9, "strong");
  place(svg, taken, `planet ${fixed(Math.hypot(...planet), 1)}`, along, 9);
  place(svg, taken, `v∞ ${fixed(speed, 1)}`, halfway(centre, before), 9);
  place(svg, taken, `v∞ ${fixed(speed, 1)}`, halfway(centre, after), 9);
}

/** The turn for every distance, with the one of the flight and that of the slider. */
function drawTurns(flyby, now) {
  const svg = clear($("turns")), left = 46, right = 306, top = 22, bottom = 272;
  const range = Math.log(flyby.sphere / flyby.lowest);
  const across = (periapsis) => left + ((right - left) * Math.log(periapsis / flyby.lowest)) / range;
  const largest = passPlanet(flyby, flyby.lowest).turn * 1.06 || 1,
    up = (turn) => bottom - ((bottom - top) * turn) / largest;
  for (const value of ticks(0, largest, 5))
    svg.append(make("path", { d: `M${left} ${up(value)}H${right}`, stroke: color.grid }),
      label(left - 6, up(value) + 4, `${plain(value)}°`, { "text-anchor": "end" }));
  for (let power = Math.ceil(Math.log10(flyby.lowest)); 10 ** power <= flyby.sphere; power++)
    svg.append(make("path", { d: `M${across(10 ** power)} ${top}V${bottom + 5}`, stroke: color.grid }),
      label(clamp(across(10 ** power), left + 18, right - 24), bottom + 19, (10 ** power).toLocaleString("en-US"),
        { "text-anchor": "middle" }));
  let path = "";
  for (let k = 0; k <= 80; k++) {
    const periapsis = flyby.lowest * Math.exp((k / 80) * range);
    path += `${k ? "L" : "M"}${across(periapsis).toFixed(1)} ${up(passPlanet(flyby, periapsis).turn).toFixed(1)}`;
  }
  const flown = [across(flyby.periapsis), up(flyby.turn)], here = [across(state.periapsis), up(now.turn)];
  svg.append(make("path", { d: path, stroke: color.soft, "stroke-width": 2 }),
    make("path", { d: `M${flown[0]} ${bottom}V${flown[1]}H${left}`, stroke: color.ink, "stroke-dasharray": "3 3" }),
    make("circle", { cx: flown[0], cy: flown[1], r: 4.5, fill: color.ink }),
    make("circle", { cx: here[0], cy: here[1], r: 8, stroke: color.ink, "stroke-width": 2 }),
    label((left + right) / 2, 309, "Closest approach from the center [km]", { "text-anchor": "middle" }),
    label(4, 13, "Turn"));
  const late = flown[0] > 190;
  svg.append(label(flown[0] + (late ? -12 : 12), Math.max(flown[1] - 20, top + 10), "as flown",
    { class: "strong", "text-anchor": late ? "end" : "start" }));
}

// ---- Match points ----------------------------------------------------------------------------------------------- //

const GAPS = [["Distance from the Sun", "r", " km"], ["Angle around the Sun", "θ", "°"],
  ["Speed away from the Sun", "u", " m/s"], ["Speed along the orbit", "v", " m/s"]];

function buildMatch() {
  const only = data.forward_only, weighted = state.flight.legs.some(({ match }) => match.weights.some((w) => w !== 1) ||
    (match.late_weight && match.late_weight !== 1));
  $("match-title").textContent = only ? "Arrival at the target" : "Where the arcs meet";
  tabs($("match-tabs"),
    state.flight.legs.map((_, k) => `${data.bodies[k]} to ${data.bodies[k + 1]}`), state.match, chooseMatch);
  clear($("cost-formula")).append(math(i("J"), equal,
    `<munder>${o("∑")}${many("<mtext>gaps</mtext>")}</munder>`, i("w"),
    `<msup>${many(o("("), over(i("Δ"), i("τ")), o(")"))}${n(2)}</msup>`),
  make("p", { class: "soft" }, "Δ is a gap, τ its tolerance and w its weight. " + (weighted
    ? "A gap as large as its tolerance costs its weight."
      : "All weights are 1, so a gap as large as its tolerance costs 1.")));
  const costs = state.flight.legs.map((leg) => leg.match.cost);
  chooseMatch(costs.indexOf(Math.max(...costs)));
}

function chooseMatch(k) {
  state.match = k;
  press($("match-tabs"), k);
  const { match, arcs } = state.flight.legs[k], from = data.bodies[k], to = data.bodies[k + 1];
  const size = `${short(match.distance)} km and ${short(match.speed)} m/s`;
  $("match-text").textContent = data.forward_only
    ? `This solver flies from ${from} to the end, and compares the spacecraft with ${to}. It misses it by ${size}.`
    : `The solver flies this leg forward from ${from} and backward from ${to}. Both arcs end in the middle of the ` +
      `flight time, where they miss each other by ${size}.`;
  drawPlaces(match, arcs, k);
  drawSpeeds(match, k);
  fillGaps(match);
}

/** The picture of a gap: a box of the tolerances around the end of the forward arc, and how much fits [units]. */
function gapPicture(svg, gap, tolerance, unit) {
  clear(svg);
  const half = 1.45 * Math.max(Math.abs(gap[0]), Math.abs(gap[1]), ...tolerance), scale = 150 / half;
  const at = ([x, y]) => [160 + scale * x, 160 - scale * y], [w, h] = tolerance.map((t) => t * scale);
  svg.append(make("path", { d: "M0 160H320M160 0V320", stroke: color.grid }));
  const seen = Math.max(w, h) > 4;
  const box = make("rect", { x: 160 - w, y: 160 - h, width: 2 * w, height: 2 * h,
    stroke: color.soft, "stroke-dasharray": "5 4" });
  const step = ticks(0, half * 0.9, 2)[1] || half / 2, length = step * scale;
  svg.append(box, make("path", { d: `M12 306v4h${length}v-4`, stroke: color.soft, "stroke-width": 1.5 }),
    label(14, 300, `${step >= 1000 ? fixed(step) : plain(step)} ${unit}`));
  return { at, half, seen };
}

function drawPlaces(match, arcs, k) {
  const svg = $("places"),
    [cos, sin] = [Math.cos((match.angle * Math.PI) / 180), Math.sin((match.angle * Math.PI) / 180)];
  const [origin, other] = match.ends;
  const local = ([x, y]) => {
    const a = (x - origin[0]) * KM_PER_AU, b = (y - origin[1]) * KM_PER_AU;
    return [a * cos + b * sin, b * cos - a * sin];
  };
  const gap = local(other), tolerance = [match.tolerances[0], (match.tolerances[1] * Math.PI * match.radius) / 180];
  const { at, half, seen } = gapPicture(svg, gap, tolerance, "km");
  arcs.forEach((arc, side) => {
    const points = arc.x.map((x, j) => local([x, arc.y[j]]));
    if (!side) points.reverse();  // from the match point on
    points[0] = side ? gap : [0, 0];
    const path = [];
    for (let j = 0; j < points.length; j++) {
      const size = Math.hypot(...points[j]), limit = 20 * half;
      if (size <= limit) { path.push(at(points[j])); continue; }
      const last = points[j - 1] || [0, 0], length = Math.hypot(points[j][0] - last[0], points[j][1] - last[1]);
      path.push(at(last.map((c, axis) => c + ((points[j][axis] - c) * Math.min(limit, length)) / length)));
      break;
    }
    svg.append(make("path", { d: "M" + path.map((p) => p.map((c) => c.toFixed(1)).join(" ")).join("L"),
      stroke: legColor(k),
      "stroke-width": 2.4, "stroke-dasharray": side ? "8 4" : undefined }));
  });
  markEnds(svg, at, gap);
  const second = data.forward_only ? "the target" : "the backward arc, dashed";
  $("places-text").textContent = `Places. Filled: end of the forward arc. Open: ${second}. ` +
    (seen ? "Box: tolerances. " : "The tolerances are too small to see at this scale. ") + "The Sun is on the left.";
}

function drawSpeeds(match) {
  const svg = $("speeds"), [[u1, v1], [u2, v2]] = match.speeds, gap = [(u2 - u1) * 1000, (v2 - v1) * 1000];
  const { at, seen } = gapPicture(svg, gap, match.tolerances.slice(2), "m/s");
  markEnds(svg, at, gap);
  svg.append(label(314, 152, "away from the Sun, u", { "text-anchor": "end" }), label(168, 14, "along the orbit, v"));
  $("speeds-text").textContent = "Velocities at the same place, from that of the forward arc. " +
    (seen ? "Box: tolerances." : "The tolerances are too small to see at this scale.");
}

function markEnds(svg, at, gap) {
  const a = at([0, 0]), b = at(gap);
  svg.append(make("path", { d: `M${a}L${b}`, stroke: color.alarm, "stroke-width": 2, "stroke-dasharray": "2 3" }),
    make("circle", { cx: b[0], cy: b[1], r: 7, fill: "none", stroke: color.ink, "stroke-width": 2 }),
    make("circle", { cx: a[0], cy: a[1], r: 3.6, fill: color.ink }));
}

function fillGaps(match) {
  const head = (...names) => make("tr", {}, ...names.map((name) => make("th", { scope: "col" }, name)));
  const rows = GAPS.map(([name, symbol, unit], k) => [`${name}, ${symbol}`, short(match.gaps[k]) + unit,
    trimmed(match.tolerances[k]) + unit, match.weights[k], match.costs[k]]);
  if (match.late_weight) rows.push(["Flight time, from the wanted one", `${short(match.late)} days`,
    `${trimmed(match.late_tolerance)} days`, match.late_weight, match.late_cost]);
  const weighted = rows.some((row) => row[3] !== 1);
  const line = ([name, gap, tolerance, weight, cost]) => make("tr", {}, make("th", { scope: "row" }, name),
    make("td", {}, gap), make("td", {}, tolerance), ...(weighted ? [make("td", {}, trimmed(weight))] : []),
    make("td", cost > 1 ? { class: "over" } : {}, short(cost)));
  const { legs, gap_cost: gaps } = state.flight, several = legs.length > 1;
  const foot = make("tr", { class: "sum" },
    make("th", { scope: "row", colspan: weighted ? 4 : 3 }, several ? "This leg" : "Together"),
    make("td", {}, short(match.cost)));
  const all = make("tr", {}, make("th", { scope: "row", colspan: weighted ? 4 : 3 },
    `${match.late_weight ? "Without the flight time" : "All legs"}, closed up to 1`),
  make("td", gaps > 1 ? { class: "over" } : {}, short(gaps)));
  clear($("gaps")).append(make("thead", {}, head("Gap", "Δ", "τ", ...(weighted ? ["w"] : []), "Cost")),
    make("tbody", {}, ...rows.map(line), foot, ...(several || match.late_weight ? [all] : [])));
}

// ---- Time ------------------------------------------------------------------------------------------------------- //

const slider = $("time");
let clockText = "", marker = null, shown = 0, last = 0;

/** The strip under the page: a thick line where the engine runs, in the color of the leg, and the planets. */
function buildStrip() {
  const svg = clear($("legs")), box = $("strip").getBoundingClientRect(), { flight, arcs } = state;
  const width = box.width, height = box.height, y = height / 2, left = 12, right = width - 12;
  if (!width) return;
  const across = (day) => left + ((right - left) * day) / flight.days;
  svg.setAttribute("viewBox", `0 0 ${width} ${height}`);
  for (const arc of arcs) {
    for (const [first, until, on] of parts(arc))
      svg.append(make("path", {
        d: `M${across(arc.day[first]) - 0.5} ${y}H${across(arc.day[until]) + 0.5}`, stroke: legColor(arc.leg),
        "stroke-width": on ? 10 : 2.5 }));
  }
  marker = make("path", { d: `M0 1V${height - 1}`, stroke: color.ink, "stroke-width": 3 });
  marker.across = across;
  svg.append(marker);
  flight.encounters.forEach(({ day }, k) => svg.append(
    make("circle", { cx: across(day), cy: y, r: 10, fill: color.paper, stroke: color.ink }),
    label(across(day), y + 4.5, k + 1, { class: "strong", "text-anchor": "middle" })));
}

/** Move to a day of the flight. */
function go(day) {
  state.day = clamp(day, 0, state.flight.days);
  drawMoving();
  showTime();
}

/** Everything beside the map that changes with the time. */
function showTime() {
  const now = moment(state.day), x = chart.left + ((chart.right - chart.left) * state.day) / state.flight.days;
  slider.value = state.day;
  slider.setAttribute("aria-valuetext", date(state.day));
  if (marker) marker.setAttribute("transform", `translate(${marker.across(state.day).toFixed(1)} 0)`);
  if (chart.cursor) chart.cursor.setAttribute("transform", `translate(${x.toFixed(1)} 0)`);
  for (const [node, name, unit, digits] of chart.values) {
    const value = now.get(name), off = name === "angle" && !(now.get("thrust") > 0);
    node.textContent = off ? "–" : fixed(value, digits) + (unit === "°" ? unit : ` ${unit}`);
  }
  const text = date(state.day);
  if (text !== clockText) {
    clockText = text;
    clear($("clock")).append(make("b", {}, text), `day ${fixed(state.day)} of ${fixed(state.flight.days)}`);
  }
  NUMBERS.forEach(([, words], k) => { cells[k].textContent = words(now); });
  drawDial(now);
  showEquations(now);
}

const ICONS = { play: "M4 2.5L18 10L4 17.5Z", pause: "M4 3h4v14H4ZM12 3h4v14h-4Z" };

function play(on) {
  state.playing = on;
  if (on && state.day >= state.flight.days - 1e-6) state.day = 0;
  clear($("play")).append(make("svg", { viewBox: "0 0 20 20" }, make("path", { d: on ? ICONS.pause : ICONS.play })));
  $("play").setAttribute("aria-label", on ? "Pause" : "Play");
  if (on) { last = 0; requestAnimationFrame(step); } else showTime();
}

/** One picture of the film. The texts change less often, as nobody can read so fast. */
function step(time) {
  if (!state.playing) return;
  const passed = last ? Math.min(time - last, 100) / 1000 : 0;
  last = time;
  state.day = Math.min(state.day + passed * +$("speed").value, state.flight.days);
  drawMoving();
  if (time - shown > 90) { shown = time; showTime(); }
  if (state.day >= state.flight.days) play(false); else requestAnimationFrame(step);
}

function buildSpeeds() {
  const best = state.flight.days / 30, all = [1, 2, 5, 10, 20, 50, 100, 200, 500, 1000];
  const nearest = all.reduce((a, b) => (Math.abs(Math.log(b / best)) < Math.abs(Math.log(a / best)) ? b : a));
  const box = $("speed"), kept = +box.value || nearest;
  clear(box).append(...all.map((days) => make("option", { value: days }, `${days} day${days > 1 ? "s" : ""}/s`)));
  box.value = kept;
}

// ---- Start ------------------------------------------------------------------------------------------------------ //

function showVerdict(flight) {
  const box = clear($("verdict"));
  box.className = flight.closed ? "" : "open";
  if (!flight.closed) box.append(make("b", {}, "This is not a flight"));
  box.append(flight.verdict);
  if (!flight.closed && flight.legs.length)
    box.append(" The page shows the best that the search has found. The spacecraft jumps across every gap.");
}

function choose(k) {
  const flight = data.flights[k];
  state.flight = flight;
  press($("choices"), k);
  showVerdict(flight);
  if (!flight.legs.length) return;
  state.arcs = flight.legs.flatMap((leg, index) => leg.arcs.map((arc) => Object.assign(arc, { leg: index })));
  state.day = Math.min(state.day, flight.days);
  Object.assign(map, { leg: -1, size: flight.views[0] });
  slider.max = flight.days;
  $("summary").textContent = `${date(0)} to ${date(flight.days)}, ${fixed(flight.days)} days ` +
    `(${fixed(flight.days / 365.25, 1)} years), ${fixed(100 * flight.propellant, 1)} % of the mass is propellant`;
  $("main").hidden = $("transport").hidden = false;
  buildSpeeds();
  buildMapButtons();
  buildKey();
  buildNumbers();
  buildRoute();
  buildEquations();
  tabs($("flyby-tabs"), flight.flybys.map((f) => `${f.number} ${f.body}`), 0, chooseFlyby);
  chooseFlyby(0);
  state.match = 0;
  buildMatch();
  fit();
}

/** Whatever depends on the size of the window. */
function fit() {
  sizeMap();
  buildStrip();
  buildHistories();
}

function listen() {
  slider.addEventListener("input", () => { if (state.playing) play(false); go(+slider.value); });
  $("play").addEventListener("click", () => play(!state.playing));
  $("periapsis").addEventListener("input", (event) => {
    const flyby = state.flight.flybys[state.flyby];
    setPeriapsis(flyby.lowest * (flyby.sphere / flyby.lowest) ** (event.target.value / 1000), false);
  });
  $("as-flown").addEventListener("click", () => setPeriapsis(state.flight.flybys[state.flyby].periapsis));
  const histories = $("histories");
  const seek = (event) => {
    const x = event.clientX - histories.getBoundingClientRect().left;
    if (x >= chart.left - 8) go(((x - chart.left) / (chart.right - chart.left)) * state.flight.days);
  };
  histories.addEventListener("pointerdown", seek);
  histories.addEventListener("pointermove", (event) => { if (event.buttons) seek(event); });
  document.addEventListener("keydown", (event) => {
    const { target, key } = event;
    if (event.ctrlKey || event.altKey || event.metaKey ||
      target.id === "periapsis" || target.tagName === "SELECT") return;
    const days = event.shiftKey ? 30 : 1, { flight } = state;
    if (key === " ") {
      if (target.tagName === "BUTTON" || target.tagName === "SUMMARY") return;
      play(!state.playing);
    } else if (key === "ArrowRight") go(state.day + days);
    else if (key === "ArrowLeft") go(state.day - days);
    else if (target === slider && key === "Home") go(0);
    else if (target === slider && key === "End") go(flight.days);
    else return;
    event.preventDefault();
  });
  let size = "";
  new ResizeObserver(() => {
    const box = $("map").getBoundingClientRect(), next = `${box.width} ${box.height} ${window.innerWidth}`;
    if (next !== size) { size = next; fit(); }
  }).observe($("map"));
}

pairs($("facts"), data.facts);
$("sun-mu").textContent = fixed(data.sun_mu);
tabs($("choices"), data.flights.map(
  (f) => `${fixed(100 * f.propellant, 1)} % propellant, ${fixed(f.days)} days`), 0, choose);
prepareMap();
choose(0);
if (state.flight.legs.length) { listen(); play(false); }
})();
