// Festive decorations, loaded only in season by Christmas.astro.
// Only ever ADD elements to <body> and use CSS; never touch the site's own elements.

// nf-co.re navigates between pages without a reload (Astro ClientRouter): each swap replaces <body>,
// prunes unknown <head> styles and resets <html> classes. remount() below puts everything back.
const root = document.documentElement;
let enabled = localStorage.getItem("xmas") !== "off";
root.classList.toggle("xmas-on", enabled);

const style = document.createElement("style");
style.id = "xmas-style";
style.textContent = `
    .xmas { pointer-events: none; }
    html:not(.xmas-on) .xmas { display: none !important; }

    /* String lights */
    #xmas-lights {
      position: fixed; top: 0; left: 0; right: 0; height: 18px;
      display: flex; justify-content: space-around; z-index: 99999;
      border-top: 2px solid #2b3a2b;
    }
    #xmas-lights span {
      width: 10px; height: 14px; margin-top: 2px; border-radius: 50%;
      animation: xmas-blink 1.2s infinite alternate;
    }
    #xmas-lights span:nth-child(4n+1) { background:#e53935; color:#e53935; }
    #xmas-lights span:nth-child(4n+2) { background:#24b064; color:#24b064; animation-delay:.3s; } /* nf-core green */
    #xmas-lights span:nth-child(4n+3) { background:#fdd835; color:#fdd835; animation-delay:.6s; }
    #xmas-lights span:nth-child(4n)   { background:#1e88e5; color:#1e88e5; animation-delay:.9s; }
    @keyframes xmas-blink {
      from { opacity:.35; box-shadow:none; }
      to   { opacity:1;   box-shadow:0 0 8px 2px currentColor; }
    }

    /* Drop the fixed navbar below the lights, and everything under it by the same amount */
    html.xmas-on { --xmas-drop: 26px; }
    html.xmas-on .navbar.fixed-top { padding-top: var(--xmas-drop) !important; }
    html.xmas-on body { padding-top: var(--xmas-drop); }
    html.xmas-on .sticky-top-under { top: calc(4rem + var(--xmas-drop)); }
    /* The search modal goes above the taller navbar and all the decorations */
    html.xmas-on .DocSearch-Container { z-index: 100002; }

    /* Under the navbar (1030); the hat too, unless it's on the navbar's own logo */
    #xmas-snow { position: absolute; top: 0; left: 0; z-index: 1029; }

    /* Santa hat on the logo's apple core; size is set from the logo's height in JS */
    #xmas-hat {
      position: fixed; z-index: 1029;
      transform: rotate(14deg); transform-origin: bottom center;
      filter: drop-shadow(0 2px 1px rgba(0,0,0,.25));
    }

    /* Snowman peeking from the bottom-left */
    #xmas-snowman {
      position: fixed; left: 18px; bottom: -6px; font-size: 34px; z-index: 99996;
      animation: xmas-peek 6s ease-in-out infinite;
    }
    @keyframes xmas-peek {
      0%, 60%, 100% { transform: translateY(22px) rotate(0); }
      70%, 90%      { transform: translateY(0) rotate(-8deg); }
      80%           { transform: translateY(0) rotate(8deg); }
    }

    /* Click bursts */
    .xmas-spark { position: fixed; z-index: 100001; font-size: 16px; }
    .xmas-snowball {
      width: 14px; height: 14px; border-radius: 50%; background: #fff;
      box-shadow: 0 0 0 1px #aabbd0, 0 2px 4px rgba(0,0,0,.3);
    }

    /* Clickable toys. Below xl the navbar brand and menu button would sit under the canes, so no canes there */
    #xmas-snowman, #xmas-hat, .xmas-cane { pointer-events: auto; cursor: pointer; }
    @media (max-width: 1199.98px) { .xmas-cane { display: none; } }

    /* Candy-cane stripes: shared pattern */
    .xmas-cane-flash {
      position: fixed; z-index: 99995;
      background: repeating-linear-gradient(135deg, #e53935 0 8px, transparent 8px 20px);
      background-size: 28.28px 28.28px; /* one stripe period at 45°, so the slide loops seamlessly */
      animation: xmas-stripe-slide .7s linear infinite;
    }
    @keyframes xmas-stripe-slide { to { background-position: 28.28px 0; } }

    /* Candy canes hanging from the light string at both edges, swinging */
    .xmas-cane {
      position: fixed; top: 10px; width: 22px; height: 46px; z-index: 99999;
      transform-origin: top center; animation: xmas-swing 3s ease-in-out infinite alternate;
    }
    .xmas-cane.left  { left: 14px; }
    .xmas-cane.left2 { left: 46px; top: 12px; height: 36px; animation-delay: -1.2s; }
    .xmas-cane.right { right: 14px; transform: scaleX(-1); animation-name: xmas-swing-flip; }
    .xmas-cane.right2 { right: 46px; top: 12px; height: 36px; transform: scaleX(-1);
      animation-name: xmas-swing-flip; animation-delay: -.8s; }
    @keyframes xmas-swing      { from { rotate: -7deg; } to { rotate: 7deg; } }
    @keyframes xmas-swing-flip { from { rotate: 7deg; } to { rotate: -7deg; } }

    /* CSS-only candy-cane bits: horizontal rules and the scrollbar */
    html.xmas-on hr {
      border: 0; height: 6px; opacity: 1; border-radius: 3px;
      background: repeating-linear-gradient(135deg, #e53935 0 6px, #fff 6px 12px);
    }
    html.xmas-on ::-webkit-scrollbar { width: 12px; }
    html.xmas-on ::-webkit-scrollbar-thumb {
      border-radius: 6px; border: 2px solid transparent; background-clip: padding-box;
      background-image: repeating-linear-gradient(135deg, #e53935 0 6px, #fff 6px 12px);
    }

    /* CSS-only whimsy on the page itself (safe: no DOM changes) */
    html.xmas-on h1:not(:has(svg))::before { content: "🎄 "; } /* skip the homepage logo h1 */
    html.xmas-on tbody tr:hover > * {
      background-image: repeating-linear-gradient(135deg,
        rgba(229,57,53,.08) 0 12px, rgba(36,176,100,.08) 12px 24px) !important;
    }
    html.xmas-on :is(button, .btn):not(.DocSearch-Button):hover { animation: xmas-wiggle .35s ease-in-out; }
    @keyframes xmas-wiggle {
      25% { transform: rotate(-2deg); } 75% { transform: rotate(2deg); }
    }

    #xmas-toggle {
      position: fixed; bottom: 16px; right: 16px; z-index: 100000;
      border: none; border-radius: 50%; width: 40px; height: 40px;
      font-size: 22px; cursor: pointer; background: #c62828;
      box-shadow: 0 2px 6px rgba(0,0,0,.3);
      transition: background .2s, filter .2s, opacity .2s;
    }
    html:not(.xmas-on) #xmas-toggle { background: #6c757d; filter: grayscale(1); opacity: .6; }
    html:not(.xmas-on) #xmas-toggle:hover { opacity: 1; }

    @media (prefers-reduced-motion: reduce) {
      #xmas-lights span, #xmas-snowman { animation: none; }
      #xmas-snow, .xmas-spark { display: none; }
      .xmas-cane, .xmas-cane-flash { animation: none; }
      html.xmas-on :is(button, .btn):hover { animation: none; }
    }
  `;
document.head.appendChild(style);

const keep = []; // our permanent elements, re-attached after each page swap
const add = (html, temp) => {
  document.body.insertAdjacentHTML("beforeend", html);
  const el = document.body.lastElementChild;
  if (!temp) keep.push(el);
  return el;
};

// --- Lights ---
const lights = add('<div id="xmas-lights" class="xmas"></div>');
const string = () => (lights.innerHTML = "<span></span>".repeat(Math.ceil(innerWidth / 40)));
string();
addEventListener("resize", string);

// --- Snowman ---
const snowman = add('<div id="xmas-snowman" class="xmas" aria-hidden="true">⛄</div>');

// --- Candy canes (SVG: white hook with red stripes clipped to it, dark outline) ---
const cane = (cls) =>
  add(`<svg class="xmas xmas-cane ${cls}" viewBox="0 0 22 46" aria-hidden="true">
    <defs>
      <pattern id="xmas-cane-stripes-${cls}" width="6" height="6" patternUnits="userSpaceOnUse" patternTransform="rotate(40)">
        <rect width="6" height="6" fill="#fff"/><rect width="3" height="6" fill="#e53935"/>
      </pattern>
    </defs>
    <path d="M6 44 V12 a5 5 0 0 1 10 0 v3" fill="none" stroke="#333" stroke-width="7" stroke-linecap="round"/>
    <path d="M6 44 V12 a5 5 0 0 1 10 0 v3" fill="none" stroke="url(#xmas-cane-stripes-${cls})" stroke-width="5" stroke-linecap="round"/>
  </svg>`);
const canes = ["left", "left2", "right", "right2"].map(cane);

// --- Snowfall ---
const canvas = add('<canvas id="xmas-snow" class="xmas"></canvas>');
const ctx = canvas.getContext("2d");
// The canvas scrolls with the page instead of being fixed: browsers scroll off the main thread, so a fixed canvas
// redrawn each frame trails the page and jitters. Half a viewport of margin each side covers fast flings.
let canvasTop = 0;
function placeCanvas() {
  // Kept inside the body so it never makes the page longer
  const pageHeight = Math.max(document.body.getBoundingClientRect().bottom + scrollY, root.clientHeight);
  const h = Math.min(Math.floor(pageHeight), innerHeight * 2);
  if (canvas.width !== root.clientWidth) canvas.width = root.clientWidth;
  if (canvas.height !== h) canvas.height = h;
  canvasTop = Math.floor(Math.max(0, Math.min(scrollY - innerHeight / 2, pageHeight - h)));
  canvas.style.top = canvasTop + "px";
}
// --- Settling snow: some flakes stop when they fall onto something solid, and pile up there ---
const LANDING_SHARE = 0.3;
const BLIZZARD_LANDING_SHARE = 0.15; // lower, as every landing flake costs a hit-test per frame
const CELL = 3; // px grid that settled flakes snap to
const MAX_SETTLED = 20000;
const settled = new Map(); // grid cell -> settled flake in page coordinates, oldest first
const cellKey = (c, r) => c * 1e6 + r;
// Fixed things don't scroll with the page, so snow can't sit on them
const IGNORE = ".fixed-top, .sticky-top, .navbar, #xmas-toggle, #xmas-snowman, .xmas-cane";
let looks = new WeakMap();
let looksTheme = root.dataset.bsTheme;
const visible = (colour) => !/^transparent$|^rgba\(.*,\s*0\)$/.test(colour);
function look(el) {
  let l = looks.get(el);
  if (!l) {
    const cs = getComputedStyle(el);
    l = {
      solid:
        el instanceof SVGGeometryElement ||
        ["IMG", "VIDEO", "CANVAS"].includes(el.tagName) ||
        cs.backgroundImage !== "none" ||
        (parseFloat(cs.borderTopWidth) > 0 && cs.borderTopStyle !== "none" && visible(cs.borderTopColor)),
      bg: visible(cs.backgroundColor) ? cs.backgroundColor : null,
    };
    looks.set(el, l);
  }
  return l;
}
function backdrop(el) {
  for (; el; el = el.parentElement) if (look(el).bg) return look(el).bg;
  return null;
}
// A flake lands when it moves onto something that looks different from what it was falling past:
// a shape, an image, a top border or a new background colour. Moving out of a box onto its parent doesn't count.
function landsOn(el, prev) {
  if (!el || !prev || el === prev || el.contains(prev)) return false;
  const l = look(el);
  return l.solid || (l.bg !== null && l.bg !== backdrop(prev));
}
function addSettled(c, r, radius) {
  const k = cellKey(c, r);
  if (settled.has(k)) return;
  settled.set(k, { x: c * CELL, y: r * CELL, r: Math.max(radius, 2) });
  if (settled.size > MAX_SETTLED) settled.delete(settled.keys().next().value);
}
function settle(f, c, r) {
  addSettled(c, r, f.r);
  if (f.loose || (f.blizzard && performance.now() > blizzardUntil)) f.gone = true;
  else {
    f.y = -5;
    f.x = Math.random() * canvas.width;
    f.over = null;
  }
}
// Knock settled snow within `radius` of a viewport point back into the air
function disturb(x, y, radius, spread) {
  for (const [k, p] of settled) {
    const dx = p.x - x,
      dy = p.y - lastScrollY - y;
    if (dx * dx + dy * dy > radius * radius) continue;
    settled.delete(k);
    const f = flake(false);
    Object.assign(f, { x: p.x, y: p.y - lastScrollY, r: p.r, vx: (Math.random() - 0.5) * spread });
    Object.assign(f, { lands: true, loose: true, wait: 20 }); // falls clear before it can land again
    flakes.push(f);
  }
}
function clearSettled() {
  settled.clear();
  for (const f of flakes) f.over = null;
  seen.clear();
  since = performance.now();
  pending = [];
}

// --- Catch-up: flakes only fall on screen, so a strip of page that scrolls into view
// gets the snow that would have settled on it while it was off-screen ---
const STRIP = 100; // px of page per strip
const CATCHUP_CAP = 400; // flakes per strip, about 3 minutes of snowfall
const HIT_TEST_BUDGET = 1500; // per frame, so a big catch-up spreads over a few frames
const seen = new Map(); // strip -> when it was last fully on screen
let since = performance.now();
let pending = []; // strips owed one flake each
const floors = new Map(); // (column, strip) -> row a flake comes to rest on, or -1; reset after each catch-up
function catchUp() {
  const now = performance.now();
  const navBottom = document.querySelector(".navbar")?.getBoundingClientRect().bottom ?? 0;
  const first = Math.ceil((scrollY + navBottom) / STRIP);
  const last = Math.floor((scrollY + innerHeight) / STRIP) - 1;
  // Landing flakes per ms crossing any line across the page, at the normal snowfall rate
  const rate = (120 * LANDING_SHARE * 0.9) / innerHeight / 16.7;
  for (let i = first; i <= last; i++) {
    const missed = now - (seen.get(i) ?? since);
    seen.set(i, now);
    if (missed > 1000) for (let n = Math.min(CATCHUP_CAP, Math.round(missed * rate)); n > 0; n--) pending.push(i);
  }
  let budget = HIT_TEST_BUDGET;
  while (pending.length && budget > 0) {
    const i = pending.pop();
    if (i >= first && i <= last) budget -= dropInto(i);
  }
  if (!pending.length) floors.clear();
}
// Drop one flake straight down through strip `i`, piling and sliding like falling flakes do. Returns hit-tests used.
function dropInto(i) {
  let tests = 0;
  const top = Math.floor((i * STRIP) / CELL),
    bottom = Math.floor(((i + 1) * STRIP) / CELL);
  const floor = (c) => {
    const k = cellKey(c, i);
    if (!floors.has(k)) {
      let over = null,
        row = -1;
      for (let r = top - 1; r < bottom && row < 0; r++, tests++) {
        let el = document.elementFromPoint(c * CELL, r * CELL - scrollY);
        if (el && el.closest(IGNORE)) el = null;
        if (landsOn(el, over)) row = r - 1;
        over = el;
      }
      floors.set(k, row);
    }
    return floors.get(k);
  };
  let c = Math.round((Math.random() * innerWidth) / CELL);
  for (let r = top; r <= floor(c); r++) {
    if (r === floor(c)) {
      addSettled(c, r, 1 + Math.random() * 2.5);
      break;
    }
    if (settled.has(cellKey(c, r + 1))) {
      const side = (Math.random() < 0.5 ? [-1, 1] : [1, -1]).find((d) => !settled.has(cellKey(c + d, r + 1)));
      if (!side) {
        addSettled(c, r, 1 + Math.random() * 2.5);
        break;
      }
      c += side;
    }
  }
  return tests;
}
document.addEventListener("astro:page-load", clearSettled);
let lastWidth = innerWidth;
addEventListener("resize", () => {
  if (innerWidth !== lastWidth) clearSettled();
  lastWidth = innerWidth;
});

const flake = (blizzard) => ({
  x: Math.random() * innerWidth,
  // blizzard flakes start just inside the top edge (any higher and the scroll wrap sends them to the bottom)
  y: blizzard ? -Math.random() * 4 : Math.random() * innerHeight,
  r: Math.random() * 2.5 + 1,
  s: blizzard ? Math.random() * 3 + 2 : Math.random() + 0.4,
  slant: blizzard ? 1 + Math.random() : 0,
  blizzard,
  lands: Math.random() < (blizzard ? BLIZZARD_LANDING_SHARE : LANDING_SHARE),
  over: null,
  wait: 0,
  d: Math.random() * Math.PI * 2,
  vx: 0,
  vy: 0,
  spin: 0,
});
let flakes = Array.from({ length: 120 }, () => flake(false));

// Every second snowball the snowman throws sets off a blizzard: extra fast, slanting snow that builds up, then falls away
const BLIZZARD_FLAKES = 2800;
let blizzardUntil = 0,
  blizzardToAdd = 0;
function blizzard() {
  blizzardUntil = performance.now() + 30000;
  blizzardToAdd = BLIZZARD_FLAKES - flakes.filter((f) => f.blizzard).length;
}
// Moving the cursor quickly blows nearby flakes along with it, curling them into eddies
const WIND_RADIUS = 140;
const WIND_MIN_SPEED = 40; // px per 60fps frame (~2400px/s): ordinary mouse movement stays below this
const wind = { x: -1e4, y: -1e4, t: 0, vx: 0, vy: 0 };
addEventListener(
  "pointermove",
  (e) => {
    // Measured per time, not per event, so high-polling-rate mice behave the same
    const frames = Math.max(1, e.timeStamp - wind.t) / 16.7;
    if (wind.x > -1e4) {
      wind.vx = (e.clientX - wind.x) / frames;
      wind.vy = (e.clientY - wind.y) / frames;
    }
    wind.x = e.clientX;
    wind.y = e.clientY;
    wind.t = e.timeStamp;
  },
  { passive: true },
);
// The canvas is fixed, so shift flakes by the scroll delta to make them move with the page
let lastScrollY = scrollY;
function snow() {
  const scrolled = scrollY - lastScrollY;
  lastScrollY = scrollY;
  placeCanvas();
  ctx.setTransform(1, 0, 0, 1, 0, 0);
  ctx.clearRect(0, 0, canvas.width, canvas.height);
  ctx.setTransform(1, 0, 0, 1, 0, lastScrollY - canvasTop); // draw in viewport coordinates
  // pale blue on the light theme so flakes show on white; plain white on dark
  ctx.fillStyle = root.dataset.bsTheme === "dark" ? "rgba(255,255,255,0.85)" : "rgba(170,190,225,0.85)";
  ctx.beginPath();
  // Spread the arrivals over one fall's worth of time (~4s), so the storm fills evenly instead of in a wave
  const perFrame = Math.ceil((BLIZZARD_FLAKES * 3.5) / innerHeight);
  for (let i = 0; i < perFrame && blizzardToAdd > 0; i++, blizzardToAdd--) flakes.push(flake(true));
  const gust = Math.min(1, Math.max(0, Math.hypot(wind.vx, wind.vy) - WIND_MIN_SPEED) / 40);
  if (gust) disturb(wind.x, wind.y, 50, 1);
  catchUp();
  if (root.dataset.bsTheme !== looksTheme) {
    looks = new WeakMap();
    looksTheme = root.dataset.bsTheme;
  }
  for (const f of flakes) {
    f.d += 0.01;
    const dx = f.x - wind.x,
      dy = f.y - wind.y,
      dist = Math.hypot(dx, dy);
    if (gust && dist < WIND_RADIUS) {
      const push = (1 - dist / WIND_RADIUS) * gust * 0.03;
      f.vx += wind.vx * push;
      f.vy += wind.vy * push;
      // flakes either side of the cursor's path curl in opposite directions, like a wake
      f.spin = (Math.sign(wind.vx * dy - wind.vy * dx) || 1) * (0.04 + Math.random() * 0.04);
    }
    if (f.spin) {
      const c = Math.cos(f.spin),
        sn = Math.sin(f.spin);
      [f.vx, f.vy] = [f.vx * c - f.vy * sn, f.vx * sn + f.vy * c];
      f.spin *= 0.98;
    }
    f.vx = Math.max(-4, Math.min(4, f.vx * 0.985));
    // Eddies can slow a flake's fall but never lift it
    f.vy = Math.max(-f.s * 0.8, Math.min(4, f.vy * 0.985));
    const pageYBefore = f.y + lastScrollY - scrolled;
    f.y += f.s - scrolled + f.vy;
    f.x += Math.sin(f.d) * 0.5 + f.vx + f.slant;
    if (f.lands && f.y >= 0 && f.y < innerHeight) {
      const c = Math.round(f.x / CELL);
      // Resting on settled snow? Slide down off a peak if there's room, else settle on top
      let rest = -1;
      for (let r = Math.floor(pageYBefore / CELL); r <= Math.floor((f.y + lastScrollY) / CELL); r++) {
        if (settled.has(cellKey(c, r + 1))) {
          rest = r;
          break;
        }
      }
      if (rest >= 0 && !f.wait) {
        const side = (Math.random() < 0.5 ? [-1, 1] : [1, -1]).find((d) => !settled.has(cellKey(c + d, rest + 1)));
        if (side) {
          f.x += side * CELL;
          f.y = rest * CELL - lastScrollY;
        } else settle(f, c, rest);
      } else {
        let el = document.elementFromPoint(f.x, f.y);
        if (el && el.closest(IGNORE)) el = null;
        if (f.wait) f.wait--;
        else if (landsOn(el, f.over)) {
          settle(f, c, Math.floor(pageYBefore / CELL));
          el = null;
        }
        f.over = el;
      }
    }
    if (f.x < -5) f.x += canvas.width + 10;
    else if (f.x > canvas.width + 5) f.x -= canvas.width + 10;
    if (f.y > innerHeight) {
      if (f.blizzard && performance.now() > blizzardUntil) f.gone = true;
      f.y = -5;
      f.x = Math.random() * canvas.width;
    } else if (f.y < -5) {
      f.y += innerHeight + 5;
      f.x = Math.random() * canvas.width;
    }
    ctx.moveTo(f.x, f.y);
    ctx.arc(f.x, f.y, f.r, 0, Math.PI * 2);
  }
  for (const p of settled.values()) {
    if (p.y < canvasTop - 5 || p.y > canvasTop + canvas.height + 5) continue;
    const y = p.y - lastScrollY;
    ctx.moveTo(p.x + p.r, y);
    ctx.arc(p.x, y, p.r, 0, Math.PI * 2);
  }
  ctx.fill();
  if (flakes.some((f) => f.gone)) flakes = flakes.filter((f) => !f.gone);
  wind.vx *= 0.5;
  wind.vy *= 0.5;
}

// --- Santa hat on the apple core at the right end of the nf-core logo ---
const hat = add(`<svg id="xmas-hat" class="xmas" viewBox="0 0 334 304" aria-hidden="true">
    <path d="M20 232 L112 22 Q120 0 147 0 L232 0 L208 40 Q200 52 210 66 L284 232 Z" fill="#d32f2f"/>
    <g fill="#f5f5f5">
      <rect x="2" y="226" width="300" height="76" rx="18"/>
      <circle cx="282" cy="50" r="38"/>
      <circle cx="318" cy="50" r="14"/><circle cx="307" cy="75" r="14"/><circle cx="282" cy="86" r="14"/><circle cx="257" cy="75" r="14"/><circle cx="246" cy="50" r="14"/><circle cx="257" cy="25" r="14"/><circle cx="282" cy="14" r="14"/><circle cx="307" cy="25" r="14"/>
    </g>
  </svg>`);
// The logo is on the homepage hero and in the navbar on narrow screens (desktop inner pages have none).
// Each has a light and a dark copy; the visible one is whichever has a size.
const LOGOS = [".homepage-header h1 svg", ".navbar-brand svg"]; // in order of preference
function placeHat() {
  const logo = LOGOS.flatMap((s) => [...document.querySelectorAll(s)]).find((s) => s.getBoundingClientRect().width);
  if (!logo) {
    hat.style.visibility = "hidden";
    return;
  }
  const box = logo.getBoundingClientRect();
  // The <svg> box can be wider/taller than the drawing; work out where the drawing actually is
  // (centred, keeping the viewBox's aspect ratio — the SVG default).
  const vb = logo.viewBox.baseVal,
    ar = vb && vb.width ? vb.width / vb.height : 1022 / 266;
  const cw = Math.min(box.width, box.height * ar),
    ch = cw / ar;
  const r = { left: box.left + (box.width - cw) / 2, top: box.top + (box.height - ch) / 2, width: cw, height: ch };
  const w = r.height * 0.5,
    h = (w * 304) / 334; // hat scales with the logo
  // The hero logo scrolls with the page, so the hat must too; the navbar's is fixed
  const fixed = logo.closest(".fixed-top");
  hat.style.position = fixed ? "fixed" : "absolute";
  hat.style.zIndex = fixed ? "1031" : "";
  hat.style.visibility = "";
  hat.style.width = w + "px";
  hat.style.height = h + "px";
  // apple core is centred ~89% across the logo with its top ~34% down (checked against a render of the logo SVG)
  hat.style.left = r.left + r.width * 0.895 - w * 0.42 + "px";
  hat.style.top = r.top + (fixed ? 0 : scrollY) + r.height * 0.34 - h * 1.04 + "px";
}

(function frame() {
  if (root.classList.contains("xmas-on")) {
    snow();
    placeHat();
  }
  requestAnimationFrame(frame);
})();

// --- Click bursts: a few snowflakes/stars pop out wherever you click ---
const sparks = ["❄️", "✨", "⭐", "🎁", "🍏"];
const calm = matchMedia("(prefers-reduced-motion: reduce)");
function burst(x, y, items = sparks, n = 6, dist = 40) {
  for (let i = 0; i < n; i++) {
    const s = add(`<span class="xmas xmas-spark">${items[(Math.random() * items.length) | 0]}</span>`, true);
    s.style.left = x - 8 + "px";
    s.style.top = y - 8 + "px";
    const a = (Math.PI * 2 * i) / n + Math.random() * 0.5;
    s.animate(
      [
        { transform: "translate(0,0) scale(1)", opacity: 1 },
        { transform: `translate(${Math.cos(a) * dist}px, ${Math.sin(a) * dist}px) scale(.4)`, opacity: 0 },
      ],
      { duration: 600, easing: "ease-out" },
    ).onfinish = () => s.remove();
  }
}
addEventListener(
  "pointerdown",
  (e) => {
    if (!root.classList.contains("xmas-on") || calm.matches) return;
    burst(e.clientX, e.clientY);
    disturb(e.clientX, e.clientY, 60, 4);

    // Candy-cane flash over the box you clicked (an overlay, so the site's own elements stay untouched)
    const target =
      e.target.closest &&
      e.target.closest(".card, .btn, button, a.list-group-item, .nav-link, tr, .badge, input, select");
    if (!target || target.id === "xmas-toggle") return;
    const r = target.getBoundingClientRect();
    const f = add('<div class="xmas xmas-cane-flash"></div>', true);
    Object.assign(f.style, {
      left: r.left + "px",
      top: r.top + "px",
      width: r.width + "px",
      height: r.height + "px",
      borderRadius: getComputedStyle(target).borderRadius,
    });
    f.animate([{ opacity: 0 }, { opacity: 0.22, offset: 0.25 }, { opacity: 0 }], {
      duration: 550,
      easing: "ease-out",
    }).onfinish = () => f.remove();
  },
  { passive: true },
);

// --- Toys: click the canes, hat or snowman ---
for (const c of canes) {
  c.onclick = () => {
    if (calm.matches) return;
    c.animate([{ rotate: "0deg" }, { rotate: "720deg" }], {
      duration: 1400,
      easing: "cubic-bezier(.2,.9,.3,1.15)",
    });
  };
}

hat.onclick = () => {
  if (calm.matches) return;
  hat.animate(
    { rotate: ["0deg", "-18deg", "14deg", "-9deg", "5deg", "-2deg", "0deg"] },
    {
      duration: 900,
      easing: "ease-out",
    },
  );
};

// The snowman hops and lobs a snowball in an arc, which splats into flakes where it lands
let snowballs = 0;
snowman.onclick = () => {
  if (calm.matches) return;
  if (++snowballs % 2 === 0) blizzard();
  snowman.animate(
    [
      { transform: "translateY(22px)" },
      { transform: "translateY(-50px) rotate(-15deg)", offset: 0.4 },
      { transform: "translateY(22px)" },
    ],
    { duration: 700, easing: "ease-out" },
  );
  const r = snowman.getBoundingClientRect();
  const x0 = r.left + r.width / 2,
    y0 = r.top;
  const dx = innerWidth * (0.3 + Math.random() * 0.5) - x0;
  const dy = innerHeight * (0.3 + Math.random() * 0.4) - y0;
  const peak = 150 + Math.random() * 150;
  const ball = add('<span class="xmas xmas-spark xmas-snowball"></span>', true);
  ball.style.left = x0 - 7 + "px";
  ball.style.top = y0 - 7 + "px";
  const arc = Array.from({ length: 21 }, (_, i) => {
    const t = i / 20;
    return { transform: `translate(${dx * t}px, ${dy * t - 4 * peak * t * (1 - t)}px)` };
  });
  ball.animate(arc, { duration: 900, delay: 200, fill: "backwards" }).onfinish = () => {
    ball.remove();
    burst(x0 + dx, y0 + dy, ["❄️"], 8, 50);
  };
};

// --- Toggle (also switches off the CSS whimsy) ---
const btn = add(
  '<button id="xmas-toggle" title="Toggle Christmas mode" aria-label="Toggle Christmas decorations">🎄</button>',
);
btn.setAttribute("aria-pressed", enabled);
btn.onclick = () => {
  enabled = !enabled;
  root.classList.toggle("xmas-on", enabled);
  btn.setAttribute("aria-pressed", enabled);
  localStorage.setItem("xmas", enabled ? "on" : "off");
};

function remount() {
  if (!style.isConnected) document.head.appendChild(style);
  root.classList.toggle("xmas-on", enabled);
  for (const el of keep) if (el.parentNode !== document.body) document.body.appendChild(el);
}
document.addEventListener("astro:after-swap", remount);
document.addEventListener("astro:page-load", remount); // belt and braces: fires after every navigation
