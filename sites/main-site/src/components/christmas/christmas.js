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

    #xmas-snow { position: fixed; inset: 0; z-index: 99998; }

    /* Santa hat on the logo's apple core; size is set from the logo's height in JS */
    #xmas-hat {
      position: fixed; z-index: 99997;
      transform: rotate(14deg); transform-origin: bottom center;
      filter: drop-shadow(0 2px 1px rgba(0,0,0,.25));
    }

    /* Sleigh: a slow ~20s glide across, once a minute, bobbing up and down as it goes */
    #xmas-sleigh {
      position: fixed; top: 80px; font-size: 28px; white-space: nowrap; z-index: 99996;
      animation: xmas-fly 60s linear infinite;
    }
    @keyframes xmas-fly {
      0%   { left: 105vw; }
      33%  { left: -30vw; }
      100% { left: -30vw; }
    }
    #xmas-sleigh span {
      display: inline-block; margin-right: 4px;
      animation: xmas-bob 1.8s ease-in-out infinite alternate;
    }
    /* each piece starts a little later, so the team ripples like it's galloping */
    #xmas-sleigh span:nth-child(2) { animation-delay: .25s; }
    #xmas-sleigh span:nth-child(3) { animation-delay: .5s; }
    #xmas-sleigh span:nth-child(4) { animation-delay: .75s; }
    #xmas-sleigh span:nth-child(5) { animation-delay: 1s; }
    @keyframes xmas-bob {
      from { transform: translateY(-14px) rotate(-6deg); }
      to   { transform: translateY(14px) rotate(6deg); }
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

    /* Peekaboo critters: a clipping window sits against an element's edge, so the critter
       looks like it rises out from behind that element */
    .xmas-peek { position: absolute; overflow: hidden; width: 44px; height: 44px; z-index: 99990; }
    .xmas-peek span { display: block; font-size: 34px; line-height: 44px; text-align: center; }

    /* Click bursts */
    .xmas-spark { position: fixed; z-index: 100001; font-size: 16px; }
    .xmas-snowball {
      width: 14px; height: 14px; border-radius: 50%; background: #fff;
      box-shadow: 0 0 0 1px #aabbd0, 0 2px 4px rgba(0,0,0,.3);
    }

    /* Clickable toys. Below xl the navbar brand and menu button sit under the canes, so leave those clicks alone */
    #xmas-sleigh, #xmas-snowman, #xmas-hat { pointer-events: auto; cursor: pointer; }
    @media (min-width: 1200px) { .xmas-cane { pointer-events: auto; cursor: pointer; } }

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
    html.xmas-on :is(button, .btn):hover { animation: xmas-wiggle .35s ease-in-out; }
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
      #xmas-lights span, #xmas-sleigh, #xmas-snowman { animation: none; }
      #xmas-snow, #xmas-sleigh, .xmas-spark { display: none; }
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
add(`<div id="xmas-lights" class="xmas">${"<span></span>".repeat(Math.ceil(innerWidth / 40))}</div>`);

// --- Sleigh, snowman ---
const sleigh = add(
  '<div id="xmas-sleigh" class="xmas" aria-hidden="true"><span>🦌</span><span>🦌</span><span>🛷</span><span>🍏</span><span>✨</span></div>',
);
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
const resize = () => {
  canvas.width = innerWidth;
  canvas.height = innerHeight;
};
resize();
addEventListener("resize", resize);
const flakes = Array.from({ length: 120 }, () => ({
  x: Math.random() * innerWidth,
  y: Math.random() * innerHeight,
  r: Math.random() * 2.5 + 1,
  s: Math.random() + 0.4,
  d: Math.random() * Math.PI * 2,
}));
// The canvas is fixed, so shift flakes by the scroll delta to make them move with the page
let lastScrollY = scrollY;
function snow() {
  const scrolled = scrollY - lastScrollY;
  lastScrollY = scrollY;
  ctx.clearRect(0, 0, canvas.width, canvas.height);
  // pale blue on the light theme so flakes show on white; plain white on dark
  ctx.fillStyle = root.dataset.bsTheme === "dark" ? "rgba(255,255,255,0.85)" : "rgba(170,190,225,0.85)";
  ctx.beginPath();
  for (const f of flakes) {
    f.d += 0.01;
    f.y += f.s - scrolled;
    f.x += Math.sin(f.d) * 0.5;
    if (f.y > canvas.height) {
      f.y = -5;
      f.x = Math.random() * canvas.width;
    } else if (f.y < -5) {
      f.y += canvas.height + 5;
      f.x = Math.random() * canvas.width;
    }
    ctx.moveTo(f.x, f.y);
    ctx.arc(f.x, f.y, f.r, 0, Math.PI * 2);
  }
  ctx.fill();
}

// --- Santa hat on the apple core at the right end of the nf-core logo ---
const hat = add(`<svg id="xmas-hat" class="xmas" viewBox="0 0 80 64" aria-hidden="true">
    <!-- slouchy body whose tip flops over and hangs down the right -->
    <path d="M10 48 C10 26 24 8 42 8 C58 8 68 20 70 36 C66 31 60 30 56 33 C56 26 52 20 46 18 C50 28 54 38 58 48 Z"
          fill="#d32f2f" stroke="#333" stroke-width="2.5" stroke-linejoin="round"/>
    <!-- shadow on the fold -->
    <path d="M46 18 C52 20 56 26 56 33 C54 38 56 43 58 48 L50 48 C50 36 48 26 46 18 Z" fill="#a31515"/>
    <!-- highlight -->
    <path d="M20 40 C20 28 28 16 38 13" fill="none" stroke="#ef6b6b" stroke-width="3" stroke-linecap="round"/>
    <!-- fluffy fur brim -->
    <path d="M6 46 q4-5 9 0 q4-5 9 0 q4-5 9 0 q4-5 9 0 q4-5 9 0 q4-5 9 0 q5 3 0 12 q-4 4-9 0 q-4 4-9 0 q-4 4-9 0 q-4 4-9 0 q-4 4-9 0 q-4 4-9 0 q-5-6 0-12 Z"
          fill="#fff" stroke="#333" stroke-width="2.5" stroke-linejoin="round"/>
    <!-- pom-pom dangling from the tip -->
    <circle cx="70" cy="42" r="7.5" fill="#fff" stroke="#333" stroke-width="2.5"/>
    <circle cx="68" cy="40" r="2.5" fill="#e8e8e8"/>
  </svg>`);
// The logo is on the homepage hero and in the navbar on narrow screens (desktop inner pages have none).
// Each has a light and a dark copy; the visible one is whichever has a size.
const LOGOS = ".homepage-header h1 svg, .navbar-brand svg";
function placeHat() {
  const logo = [...document.querySelectorAll(LOGOS)].find((s) => s.getBoundingClientRect().width);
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
  const w = r.height * 0.55,
    h = w * 0.8; // hat scales with the logo
  hat.style.visibility = "";
  hat.style.width = w + "px";
  hat.style.height = h + "px";
  // apple core is centred ~89% across the logo with its top ~34% down (checked against a render of the logo SVG)
  hat.style.left = r.left + r.width * 0.895 - w / 2 + "px";
  hat.style.top = r.top + r.height * 0.34 - h * 0.9 + "px";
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

// --- Toys: click the canes, snowman or sleigh ---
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
snowman.onclick = () => {
  if (calm.matches) return;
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

// The sleigh loops the loop and drops presents, which sparkle when they land
sleigh.onclick = () => {
  if (calm.matches) return;
  sleigh.animate(
    [
      { transformOrigin: "50% -60px", transform: "rotate(0deg)" },
      { transformOrigin: "50% -60px", transform: "rotate(360deg)" },
    ],
    { duration: 1000, easing: "ease-in-out" },
  );
  const r = sleigh.getBoundingClientRect();
  for (let i = 0; i < 4; i++) {
    const x = r.left + r.width * (0.2 + Math.random() * 0.6);
    const drift = (Math.random() - 0.5) * 120;
    const g = add('<span class="xmas xmas-spark" style="font-size: 24px">🎁</span>', true);
    g.style.left = x - 12 + "px";
    g.style.top = r.bottom + "px";
    const landed = `translate(${drift}px, ${innerHeight - r.bottom - 32}px) rotate(${(Math.random() - 0.5) * 540}deg)`;
    g.animate(
      [
        { transform: "translate(0,0) rotate(0deg)", opacity: 1 },
        { transform: landed, opacity: 1, offset: 0.85 },
        { transform: landed, opacity: 0 },
      ],
      { duration: 1600, delay: i * 180, easing: "cubic-bezier(.5,0,1,1)", fill: "backwards" },
    ).onfinish = () => {
      g.remove();
      burst(x + drift, innerHeight - 20, ["✨", "⭐"], 5, 30);
    };
  }
};

// --- Peekaboo: every 5-12s a winter critter peeks out from behind something on screen ---
const critters = ["🐧", "🦊", "🐻‍❄️", "🦌", "🦉", "🐿️", "🐇", "🦭", "⛄", "🎅", "🧝", "🐺", "🦔", "🐈‍⬛"];
const HIDING_SPOTS = ".card, h1, h2, h3, .btn, img, table, footer, .homepage-cta, .homepage-intro";
function peek() {
  const spots = [...document.querySelectorAll(HIDING_SPOTS)].filter((el) => {
    const r = el.getBoundingClientRect();
    return (
      r.width > 60 && r.height > 20 && r.top > 110 && r.bottom < innerHeight && r.left > 50 && r.right < innerWidth - 50
    );
  });
  if (!spots.length) return;
  const r = spots[(Math.random() * spots.length) | 0].getBoundingClientRect();
  const side = r.height > 60 ? ["top", "top", "left", "right"][(Math.random() * 4) | 0] : "top";
  const S = 44,
    x0 = scrollX,
    y0 = scrollY;
  const pos = {
    top: { left: r.left + 8 + Math.random() * (r.width - S - 16), top: r.top - S, from: "translateY(100%)", tilt: 0 },
    left: {
      left: r.left - S,
      top: r.top + 8 + Math.random() * (r.height - S - 16),
      from: "translateX(100%)",
      tilt: -25,
    },
    right: { left: r.right, top: r.top + 8 + Math.random() * (r.height - S - 16), from: "translateX(-100%)", tilt: 25 },
  }[side];
  const w = add(
    `<div class="xmas xmas-peek"><span>${critters[(Math.random() * critters.length) | 0]}</span></div>`,
    true,
  );
  w.style.left = pos.left + x0 + "px";
  w.style.top = pos.top + y0 + "px";
  const hidden = `${pos.from} rotate(${pos.tilt}deg)`;
  const out = (t) => `translate(0,0) rotate(${pos.tilt + t}deg)`;
  w.firstChild.animate(
    [
      { transform: hidden },
      { transform: out(0), offset: 0.15 },
      { transform: out(-10), offset: 0.3 }, // a little look around
      { transform: out(10), offset: 0.5 },
      { transform: out(0), offset: 0.7 },
      { transform: hidden },
    ],
    { duration: 3200, easing: "ease-in-out" },
  ).onfinish = () => w.remove();
}
(function schedule() {
  setTimeout(
    () => {
      if (enabled && !document.hidden && !calm.matches) peek();
      schedule();
    },
    5000 + Math.random() * 7000,
  );
})();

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
