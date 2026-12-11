// Festive decorations, loaded only in season by Christmas.astro.
// Only ever ADD elements to <body> and use CSS; never touch the site's own elements.

// nf-co.re navigates between pages without a reload (Astro ClientRouter): each swap replaces <body>,
// prunes unknown <head> styles and resets <html> classes. remount() below puts everything back.
const root = document.documentElement;
let enabled = localStorage.getItem("xmas") !== "off";
root.classList.toggle("xmas-on", enabled);
const savedMotion = localStorage.getItem("xmas-motion");
let motion = savedMotion ? savedMotion === "on" : !matchMedia("(prefers-reduced-motion: reduce)").matches;
root.classList.toggle("xmas-motion", motion);

// Font Awesome's duotone people-carry glyph, redrawn as two elves carrying a present. Used as a mask so it
// takes the icon's own colour; full-opacity parts are the glyph's primary layer, 40% parts its secondary.
const ELVES_SVG = `<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 -110 640 622">
  <g transform="matrix(1 0 0 -1 0 448)">
    <path d="M197 252Q183 291 148 311Q121 327 92 315Q63 301 55 270L36 190Q30 158 51 133L118 57L128 -36Q133 -62 160 -64Q177 -62 185 -52Q193 -42 192 -29L182 64Q179 84 166 99L123 148L140 219L147 198Q153 179 172 166L223 133V208L208 218L197 252ZM46 90 2 -20Q-2 -33 3 -45Q8 -56 20 -62Q33 -66 45 -61Q56 -56 62 -44L89 25L87 44L46 90ZM604 190 585 270Q577 301 548 315Q519 327 491 311Q457 290 443 252L432 218L417 208L416 133L468 166Q487 179 493 198L500 219L517 148L474 99Q461 84 458 64L448 -29Q447 -42 455 -52Q463 -62 477 -64Q505 -62 511 -36L521 57L589 133Q610 158 604 190ZM638 -20 595 90 553 44 551 25 579 -44Q587 -63 607 -64Q632 -56 637 -45Q642 -33 638 -20Z"/>
    <path opacity=".4" d="M128 448Q108 447 94 434Q81 421 80 401Q81 381 94 368Q107 354 127 354Q147 354 160 368Q174 381 174 401Q174 421 161 434Q148 447 128 448ZM511 448Q491 447 477 434Q464 421 463 401Q464 381 477 368Q490 354 510 354Q530 354 543 368Q557 381 557 401Q557 421 544 434Q532 447 511 448ZM415 304Q414 319 399 320H240Q225 319 224 304V133Q232 129 240 128H399Q408 129 416 133Z"/>
  </g>
  <g id="elf">
    <path opacity=".4" d="M86 40 48 22 84 66ZM168 40 206 22 170 66Z"/>
    <path d="M80 30Q96 -40 34 -84Q132 -66 176 30Z"/>
    <rect x="74" y="16" width="108" height="24" rx="12"/>
    <circle cx="34" cy="-84" r="16"/>
  </g>
  <use href="#elf" transform="matrix(-1 0 0 1 637 0)"/>
  <path d="M308 128h24v192h-24zM224 212h192v24H224z"/>
  <path d="M320 128C296 84 256 98 268 122C276 134 306 132 320 128ZM320 128C344 84 384 98 372 122C364 134 334 132 320 128Z"/>
  <circle cx="320" cy="124" r="11"/>
</svg>`;

const svg = (vb, body) => `<svg xmlns="http://www.w3.org/2000/svg" viewBox="${vb}">${body}</svg>`;
// Other homepage icons redrawn for Christmas, drawn as masks over the originals (keyed by CSS selector)
// Santa's legs kick `start` seconds after the image loads, then every 10s; null keeps them still
const workshop = (start, tag = "") =>
  svg("0 0 576 512", `<!--${tag}-->
    <defs><g id="leg">
      <rect x="-20" y="-72" width="40" height="74" opacity=".4"/><rect x="-25" y="-90" width="50" height="22" rx="11"/>
      <path d="M-20-86V-122Q-20-130-12-130H34Q48-130 48-115Q48-100 34-100H20V-86Z"/>
    </g></defs>
    <style>
      .kick { animation: ${start === null ? "none" : `kick 10s ${start}s infinite`}; }
      .kick.late { animation-delay: ${start + 0.2}s; }
      @keyframes kick {
        0%, 8%, 100% { transform: rotate(0); }
        1.5% { transform: rotate(-6deg); } 3% { transform: rotate(5deg); }
        4.5% { transform: rotate(-4deg); } 6% { transform: rotate(3deg); }
      }
    </style>
    <g transform="translate(124 140) rotate(-10) scale(-1 1)"><use class="kick" href="#leg"/></g>
    <g transform="translate(164 140) rotate(10)"><use class="kick late" href="#leg"/></g>
    <g transform="translate(288 480) scale(.75) translate(-288 -480)">
      <path opacity=".4" d="M32 64C32 46.33 46.33 32 64 32H128C145.7 32 160 46.33 160 64V265.4L352 155.6V265.4L544 155.6V432C544 458.5 522.5 480 496 480H80C53.49 480 32 458.5 32 432V64zM136 312C127.2 312 120 319.2 120 328V376C120 384.8 127.2 392 136 392H184C192.8 392 200 384.8 200 376V328C200 319.2 192.8 312 184 312H136zM264 312C255.2 312 248 319.2 248 328V376C248 384.8 255.2 392 264 392H312C320.8 392 328 384.8 328 376V328C328 319.2 320.8 312 312 312H264zM376 376C376 384.8 383.2 392 392 392H440C448.8 392 456 384.8 456 376V328C456 319.2 448.8 312 440 312H392C383.2 312 376 319.2 376 328V376z"/>
      <path d="M160 265.4V210.1L340.1 107.2C351.6 100.6 366.3 104.6 372.8 116.1C379.4 127.6 375.4 142.3 363.9 148.8L160 265.4zM352 265.4V210.1L532.1 107.2C543.6 100.6 558.3 104.6 564.8 116.1C571.4 127.6 567.4 142.3 555.9 148.8L352 265.4zM184 312C192.8 312 200 319.2 200 328V376C200 384.8 192.8 392 184 392H136C127.2 392 120 384.8 120 376V328C120 319.2 127.2 312 136 312H184zM312 312C320.8 312 328 319.2 328 328V376C328 384.8 320.8 392 312 392H264C255.2 392 248 384.8 248 376V328C248 319.2 255.2 312 264 312H312zM376 328C376 319.2 383.2 312 392 312H440C448.8 312 456 319.2 456 328V376C456 384.8 448.8 392 440 392H392C383.2 392 376 384.8 376 376V328z"/>
      <rect x="20" y="14" width="152" height="40" rx="20"/><circle cx="52" cy="58" r="14"/><circle cx="128" cy="56" r="11"/>
      <circle cx="176.3" cy="190.1" r="20"/><circle cx="197.0" cy="178.3" r="20"/><circle cx="217.7" cy="166.6" r="20"/><circle cx="238.3" cy="154.8" r="20"/><circle cx="259.0" cy="143.0" r="20"/><circle cx="279.7" cy="131.2" r="20"/><circle cx="300.3" cy="119.4" r="20"/><circle cx="321.0" cy="107.7" r="20"/><circle cx="341.7" cy="95.9" r="20"/><circle cx="368.3" cy="190.1" r="20"/><circle cx="389.0" cy="178.3" r="20"/><circle cx="409.7" cy="166.6" r="20"/><circle cx="430.3" cy="154.8" r="20"/><circle cx="451.0" cy="143.0" r="20"/><circle cx="471.7" cy="131.2" r="20"/><circle cx="492.3" cy="119.4" r="20"/><circle cx="513.0" cy="107.7" r="20"/><circle cx="533.7" cy="95.9" r="20"/>
    </g>
`);

const ICONS = {
  // isometric box -> present
  'svg[data-icon="mdi:package-variant"]': svg("0 0 24 24", `
    <g fill="none" stroke="#000" stroke-linejoin="round">
      <path stroke-width="1.6" d="M12 5.5 20.5 10V18L12 22.5 3.5 18V10ZM3.5 10 12 14.5 20.5 10M12 14.5V22.5"/>
      <path stroke-width="2.6" d="M7.75 7.75 16.25 12.25V20.25M16.25 7.75 7.75 12.25V20.25"/>
    </g>
    <path d="M12 10C9.4 3.4 3.6 3.6 5.6 7.4C6.8 9.6 10.4 10.1 12 10ZM12 10C14.6 3.4 20.4 3.6 18.4 7.4C17.2 9.6 13.6 10.1 12 10Z"/>
    <circle cx="12" cy="10" r="1.7"/>`),
  // progress ring -> bauble with a tick
  'svg[data-icon="mdi:progress-check"]': svg("0 0 24 24", `
    <mask id="m"><rect width="24" height="24" fill="#fff"/>
      <path d="M8.4 14.2l2.6 2.6 5-5.2" fill="none" stroke="#000" stroke-width="2" stroke-linecap="round" stroke-linejoin="round"/>
      <path d="M7 11.2a5.6 5.6 0 0 1 3.4-3.6" fill="none" stroke="#000" stroke-width="1.2" stroke-linecap="round"/>
    </mask>
    <circle cx="12" cy="14" r="8.6" mask="url(#m)"/>
    <rect x="10" y="3.6" width="4" height="2.6" rx=".6"/>
    <circle cx="12" cy="2.3" r="1.2" fill="none" stroke="#000" stroke-width=".9"/>`),
  // open source ring -> wreath with leaves and a bow
  'svg[data-icon="ri:open-source-line"]': svg("0 0 24 24", `
    <path transform="translate(12 12.6) scale(.82) translate(-12 -12)" d="M12.001 2c5.523 0 10 4.477 10 10c0 4.4-2.841 8.136-6.789 9.473l-.226.074l-2.904-7.55A2.016 2.016 0 0 0 14.001 12a2 2 0 1 0-2.083 1.998l-2.903 7.549l-.225-.074C4.842 20.136 2 16.4 2 12C2 6.477 6.477 2 12 2m0 2a8 8 0 0 0-4.099 14.872l1.48-3.849a4 4 0 1 1 5.239 0l1.479 3.85A8 8 0 0 0 12 4"/>
    <ellipse cx="4.80" cy="17.83" rx="1.9" ry=".95" transform="rotate(259 4.80 17.83)"/><ellipse cx="3.29" cy="14.45" rx="1.9" ry=".95" transform="rotate(283 3.29 14.45)"/><ellipse cx="3.29" cy="10.75" rx="1.9" ry=".95" transform="rotate(307 3.29 10.75)"/><ellipse cx="4.80" cy="7.37" rx="1.9" ry=".95" transform="rotate(331 4.80 7.37)"/><ellipse cx="19.20" cy="17.83" rx="1.9" ry=".95" transform="rotate(-79 19.20 17.83)"/><ellipse cx="20.71" cy="14.45" rx="1.9" ry=".95" transform="rotate(-103 20.71 14.45)"/><ellipse cx="20.71" cy="10.75" rx="1.9" ry=".95" transform="rotate(-127 20.71 10.75)"/><ellipse cx="19.20" cy="7.37" rx="1.9" ry=".95" transform="rotate(-151 19.20 7.37)"/>
    <path d="M12 4C9.6 0 5.6.6 6.8 3.2C7.6 4.8 10.6 4.4 12 4ZM12 4C14.4 0 18.4.6 17.2 3.2C16.4 4.8 13.4 4.4 12 4ZM11.2 4.4 9.4 8.2 11 7.6 12 4.8ZM12.8 4.4 14.6 8.2 13 7.6 12 4.8Z"/>
    <circle cx="12" cy="4" r="1.3"/>`),
  // timeline -> the release card is a present, tied with a bow on top
  'svg[data-icon="mdi:timeline-check-outline"]': svg("0 0 24 24", `
    <defs><g id="bow" fill="none" stroke-linecap="round" stroke-linejoin="round">
      <path d="M16 3.6C14.5 1.2 12 .6 12 2.4C12 4.2 14.5 4.2 16 3.6ZM16 3.6C17.5 1.2 20 .6 20 2.4C20 4.2 17.5 4.2 16 3.6ZM15.3 4.2 13.7 7.4M16.7 4.2 18.3 7.4"/>
      <circle cx="16" cy="3.7" r=".6"/></g></defs>
    <mask id="m"><rect width="24" height="24" fill="#fff"/><use href="#bow" stroke="#000" stroke-width="3"/></mask>
    <g mask="url(#m)">
      <path d="M22 4H10a2 2 0 0 0-2 2v4l-2 2l2 2v4a2 2 0 0 0 2 2h12c1.11 0 2-.89 2-2V6c0-1.11-.89-2-2-2m0 14H10V6h12zM4 8H2V2h2zm-2 8h2v6H2zm3-4c0 1.11-.89 2-2 2a2 2 0 1 1 2-2"/>
      <path d="M16 6v12M10 12h12" stroke="#000" stroke-width="2"/>
    </g>
    <use href="#bow" stroke="#000" stroke-width="1.3"/>`),
  // cloud -> snow cloud
  'svg[data-icon="mdi:cloud-outline"]': svg("0 0 24 24", `
    <path transform="translate(0 -3)" d="M6.5 20q-2.28 0-3.89-1.570Q1 16.85 1 14.58q0-1.95 1.17-3.48q1.18-1.53 3.08-1.95q.63-2.3 2.5-3.72Q9.63 4 12 4q2.93 0 4.96 2.04Q19 8.07 19 11q1.73.2 2.86 1.5q1.14 1.28 1.14 3q0 1.88-1.31 3.19T18.5 20m-12-2h12q1.05 0 1.77-.73q.73-.72.73-1.77t-.73-1.77Q19.55 13 18.5 13H17v-2q0-2.07-1.46-3.54Q14.08 6 12 6Q9.93 6 8.46 7.46Q7 8.93 7 11h-.5q-1.45 0-2.47 1.03Q3 13.05 3 14.5T4.03 17q1.02 1 2.47 1"/>
    <g fill="none" stroke="#000" stroke-width=".9" stroke-linecap="round">
      <path id="f" d="M7 18.9V22.1M5.61 19.7 8.39 21.3M5.61 21.3 8.39 19.7"/>
      <use href="#f" transform="translate(5 1.4)"/><use href="#f" transform="translate(10 0)"/>
    </g>`),
  // book -> Santa's list
  'svg[data-icon="mdi:book-information-variant"]': svg("0 0 24 24", `
    <mask id="m"><rect width="24" height="24" fill="#fff"/>
      <g fill="none" stroke="#000" stroke-width="1.2" stroke-linecap="round" stroke-linejoin="round">
        <path d="M7.8 8.6l.9.9 1.6-1.8M7.8 12.6l.9.9 1.6-1.8M7.8 16.6l.9.9 1.6-1.8M12.2 8.6H16.2M12.2 12.6H16.2M12.2 16.6H16.2"/>
        <path stroke-width=".7" d="M4 5.4H20M4 19.6H20"/>
      </g></mask>
    <g mask="url(#m)"><rect x="6" y="3" width="12" height="18"/><rect x="4" y="1.5" width="16" height="4" rx="2"/><rect x="4" y="19.5" width="16" height="4" rx="2"/></g>`),
  // magic wand -> candy-cane wand, same sparkles
  ".fa-solid.fa-wand-magic-sparkles": svg("0 0 576 512", `
    <pattern id="p" width="56" height="10" patternUnits="userSpaceOnUse" patternTransform="rotate(-10)"><rect width="20" height="10"/></pattern>
    <mask id="m"><path d="M100 478 420 100A60 60 0 0 1 511.7 177.5l-19.4 22.9" fill="none" stroke="#fff" stroke-width="64" stroke-linecap="round"/><rect width="576" height="512" fill="url(#p)"/></mask>
    <rect width="576" height="512" mask="url(#m)"/>
    <path transform="matrix(1 0 0 -1 0 448)" d="M249 443Q251 448 256 448Q261 448 263 443L277 405L315 391Q320 389 320 384Q320 379 315 377L277 363L263 325Q261 320 256 320Q251 320 249 325L235 363L196 377Q192 379 192 384Q192 389 196 391L235 405L249 443ZM7 331 64 352 85 409Q88 416 96 416Q104 416 107 409L128 352L185 331Q192 328 192 320Q192 312 185 309L128 288L107 231Q104 224 96 224Q88 224 85 231L64 288L7 309Q0 312 0 320Q0 328 7 331ZM360 75 416 96 437 152Q440 160 448 160Q456 160 459 152L480 96L537 75Q544 72 544 64Q544 56 537 53L480 32L459 -25Q456 -32 448 -32Q440 -32 437 -25L416 32L360 53Q352 56 352 64Q352 72 360 75Z"/>`),
  // pull request -> the right-hand branch becomes a candy cane, and both branches get stripes
  'svg[data-icon="octicon:git-pull-request-16"]': svg("0 0 16 16", `
    <pattern id="s" width="2" height="2" patternUnits="userSpaceOnUse" patternTransform="rotate(45)"><rect width="2" height="2" fill="#666"/><rect width="1" height="2" fill="#fff"/></pattern>
    <mask id="m"><rect width="16" height="16" fill="url(#s)"/></mask>
    <g fill="none" stroke="#000" stroke-width="1.5"><circle cx="3.75" cy="3.25" r="1.5"/><circle cx="3.75" cy="12.75" r="1.5"/></g>
    <path mask="url(#m)" fill="none" stroke="#000" stroke-width="1.5" stroke-linecap="round" d="M3.75 5.4v5.2M12 14.25V4A2.1 2.1 0 0 0 7.8 4V5.65"/>`),
  // factory -> Santa's workshop: snow on the roofs, Santa stuck in the chimney, kicking after 5s then every 10s
  'svg[data-icon="industry-alt"]': workshop(5),

  // users -> three carollers in elf hats, each hat cut out of the head below it
  'svg[data-icon="users"]': svg("0 -72 640 584", `
    <defs>
      <g id="elf-hat"><path d="M86 166Q96 90 40 52Q150 76 190 166Z"/><rect x="78" y="152" width="116" height="26" rx="13"/></g>
      <g id="elf"><path opacity=".4" d="M86 166Q96 90 40 52Q150 76 190 166Z"/><rect x="78" y="152" width="116" height="26" rx="13"/><circle cx="40" cy="52" r="17"/></g>
    </defs>
    <mask id="hat"><rect width="640" height="512" fill="#fff"/>
      <g stroke="#000" stroke-width="10" stroke-linejoin="round"><use href="#elf-hat" transform="translate(320 204.5) scale(1.75) translate(-136.3 -189.6)" stroke-width="5.7"/>
        <use href="#elf-hat" transform="translate(0 28)"/><use href="#elf-hat" transform="matrix(-1 0 0 1 640 28)"/></g>
    </mask>
      <g mask="url(#hat)"><path transform="translate(320 480) scale(.82) translate(-320 -480)" opacity=".4" d="M96 224a64 64 0 1 0-64-64 64.06 64.06 0 0 0 64 64zm480 32h-64a63.81 63.81 0 0 0-45.1 18.6A146.270 146.27 0 0 1 542 384h66a32 32 0 0 0 32-32v-32a64.06 64.06 0 0 0-64-64zm-512 0a64.06 64.06 0 0 0-64 64v32a32 32 0 0 0 32 32h65.9a146.64 146.64 0 0 1 75.2-109.4A63.810 63.81 0 0 0 128 256zm480-32a64 64 0 1 0-64-64 64.06 64.06 0 0 0 64 64z"/></g>
      <g mask="url(#hat)"><path transform="translate(320 480) scale(.82) translate(-320 -480)" d="M396.8 288h-8.3a157.53 157.53 0 0 1-68.5 16c-24.6 0-47.6-6-68.5-16h-8.3A115.23 115.23 0 0 0 128 403.2V432a48 48 0 0 0 48 48h288a48 48 0 0 0 48-48v-28.8A115.23 115.23 0 0 0 396.8 288z"/><circle cx="320" cy="204.5" r="91.8"/></g>

    <use href="#elf" transform="translate(0 28)"/><use href="#elf" transform="matrix(-1 0 0 1 640 28)"/><use href="#elf" transform="translate(320 204.5) scale(1.75) translate(-136.3 -189.6)"/>`),
  // laptop -> a Christmas tree drawn in the same chunky chevrons as the code brackets
  'svg[data-icon="laptop-code"]': svg("0 0 640 512", `
    <mask id="m"><rect width="640" height="512" fill="#fff"/>
      <path d="M272 132 320 92 368 132M248 196 320 140 392 196M224 260 320 188 416 260M320 214V298" fill="none" stroke="#000" stroke-width="30" stroke-linecap="round" stroke-linejoin="round"/>
    </mask>
    <path opacity=".4" d="M528 0H112a48.14 48.14 0 0 0-48 48v336h512V48a48.14 48.14 0 0 0-48-48zm-16 320H128V64h384z"/>
    <path mask="url(#m)" d="M624 416H381.54c-.74 19.81-14.71 32-32.74 32H288c-18.69 0-33-17.470-32.77-32H16a16 16 0 0 0-16 16v16a64.19 64.19 0 0 0 64 64h512a64.19 64.19 0 0 0 64-64v-16a16 16 0 0 0-16-16zM512 64H128v256h384z"/>`),
};
const maskUrl = (svg) => `url("data:image/svg+xml,${encodeURIComponent(svg)}")`;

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
    /* A border, not padding: the navbar has its own padding at xl, which padding here would replace */
    html.xmas-on .navbar.fixed-top { border-top: var(--xmas-drop) solid transparent; }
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

    /* Horizontal rules: a pine garland with baubles hanging every 24px */
    html.xmas-on hr {
      border: 0; height: 14px; opacity: 1;
      background:
        linear-gradient(#2e7d32, #2e7d32) top / 100% 3px no-repeat,
        linear-gradient(90deg, transparent 11.5px, #9e9e9e 11.5px 12.5px, transparent 12.5px) 0 0 / 24px 6px repeat-x,
        radial-gradient(circle at 50% 9px, #e53935 4px, transparent 4.5px) 0 0 / 72px 14px repeat-x,
        radial-gradient(circle at 50% 9px, #fdd835 4px, transparent 4.5px) 24px 0 / 72px 14px repeat-x,
        radial-gradient(circle at 50% 9px, #1e88e5 4px, transparent 4.5px) 48px 0 / 72px 14px repeat-x;
    }

    /* "Develop with the community" icon: elves carrying a present. The hidden ::after keeps the icon's size;
       the box is taller than the glyph so the hats fit above the heads */
    html.xmas-on .fa-duotone.fa-people-carry::after { opacity: 0; }
    html.xmas-on .fa-duotone.fa-people-carry::before {
      content: ""; top: ${-110 / 512}em; left: 0; width: 1.25em; height: ${622 / 512}em; opacity: 1;
      background: currentColor;
      mask: ${maskUrl(ELVES_SVG)} 0 0 / 100% 100% no-repeat;
    }

    ${Object.entries(ICONS)
      .map(
        ([sel, svg]) => `
    html.xmas-on ${sel} { background: currentColor; mask: ${maskUrl(svg)} center / contain no-repeat; }
    html.xmas-on ${sel} > use, html.xmas-on ${sel}::before { visibility: hidden; }`,
      )
      .join("")}

    /* The centre caroller's hat pokes above the original icon; scaling keeps the figures their original size */
    html.xmas-on svg[data-icon="users"] { transform: scale(${584 / 512}); transform-origin: 50% 100%; }

    /* Clicking the workshop swaps in a copy that kicks straight away (alternating copies, so every click restarts it) */
    html.xmas-on svg[data-icon="industry-alt"] { cursor: pointer; }
    html.xmas-on.xmas-kick-a svg[data-icon="industry-alt"] { mask-image: ${maskUrl(workshop(0, "a"))}; }
    html.xmas-on.xmas-kick-b svg[data-icon="industry-alt"] { mask-image: ${maskUrl(workshop(0, "b"))}; }
    html.xmas-on:not(.xmas-motion) svg[data-icon="industry-alt"] { mask-image: ${maskUrl(workshop(null))}; }

    /* Candy-cane scrollbar */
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
    #xmas-motion {
      position: fixed; bottom: 22px; right: 64px; z-index: 100000; pointer-events: auto;
      border: none; border-radius: 14px; padding: 4px 10px; font-size: 13px; cursor: pointer;
      background: #c62828; color: #fff; box-shadow: 0 2px 6px rgba(0,0,0,.3);
    }

    html:not(.xmas-motion) :is(#xmas-lights span, #xmas-snowman, .xmas-cane, .xmas-cane-flash) { animation: none; }
    html:not(.xmas-motion) :is(#xmas-snow, .xmas-spark) { display: none; }
    html.xmas-on:not(.xmas-motion) :is(button, .btn):hover { animation: none; }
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
const CELL = 3; // px grid that settled flakes snap to
const settled = new Map(); // grid cell -> settled flake in page coordinates, oldest first
const cellKey = (c, r) => c * 1e6 + r;
// Fixed things don't scroll with the page, so snow can't sit on them
// Masked icons fill their whole box, so snow would sit on thin air above the drawing
const IGNORE = [".fixed-top, .sticky-top, .navbar, #xmas-toggle, #xmas-snowman, .xmas-cane, .fa-people-carry", ...Object.keys(ICONS)].join(", ");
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
let navBottom = 0;
function addSettled(c, r, radius) {
  const k = cellKey(c, r);
  // Snow behind the navbar can't be seen, so none settles there
  if (settled.has(k) || r * CELL - scrollY < navBottom) return;
  settled.set(k, { x: c * CELL, y: r * CELL, r: Math.max(radius, 2) });
}
function settle(f, c, r) {
  addSettled(c, r, f.r);
  if (f.loose || (f.blizzard && performance.now() > f.until)) f.gone = true;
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
  until: blizzard ? waves.at(-1) : 0,
  lands: Math.random() < LANDING_SHARE,
  over: null,
  wait: 0,
  d: Math.random() * Math.PI * 2,
  vx: 0,
  vy: 0,
  spin: 0,
});
let flakes = Array.from({ length: 120 }, () => flake(false));

// Every second snowball the snowman throws sets off a blizzard: extra fast, slanting snow that builds up, then falls away.
// Each further pair of snowballs adds another wave of 2800 flakes that lasts its own 30s. The more waves are
// blowing, the faster and more slanted all the blizzard snow goes, so the storm eases off as each wave ends.
const BLIZZARD_FLAKES = 2800;
let waves = [], // end times of the waves still blowing
  blizzardToAdd = 0;
function blizzard() {
  waves.push(performance.now() + 30000);
  blizzardToAdd += BLIZZARD_FLAKES;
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
  waves = waves.filter((t) => t > performance.now());
  if (!waves.length) blizzardToAdd = 0;
  const boost = Math.min(waves.length, 6);
  const perFrame = Math.ceil((BLIZZARD_FLAKES * Math.max(1, waves.length) * 3.5) / innerHeight);
  for (let i = 0; i < perFrame && blizzardToAdd > 0; i++, blizzardToAdd--) flakes.push(flake(true));
  const gust = Math.min(1, Math.max(0, Math.hypot(wind.vx, wind.vy) - WIND_MIN_SPEED) / 40);
  if (gust) disturb(wind.x, wind.y, 50, 1);
  navBottom = document.querySelector(".navbar")?.getBoundingClientRect().bottom ?? 0;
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
    const speed = f.blizzard ? 0.8 + boost * 0.2 : 1;
    f.y += f.s * speed - scrolled + f.vy;
    f.x += Math.sin(f.d) * 0.5 + f.vx + f.slant * (0.7 + boost * 0.3);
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
      if (f.blizzard && performance.now() > f.until) f.gone = true;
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
    if (!root.classList.contains("xmas-on") || !motion) return;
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

// --- Toys: click the canes, hat, snowman or Santa's legs ---
document.addEventListener("click", (e) => {
  if (!e.target.closest?.('svg[data-icon="industry-alt"]')) return;
  const a = root.classList.contains("xmas-kick-a");
  root.classList.toggle("xmas-kick-a", !a);
  root.classList.toggle("xmas-kick-b", a);
});
for (const c of canes) {
  c.onclick = () => {
    if (!motion) return;
    c.animate([{ rotate: "0deg" }, { rotate: "720deg" }], {
      duration: 1400,
      easing: "cubic-bezier(.2,.9,.3,1.15)",
    });
  };
}

hat.onclick = () => {
  if (!motion) return;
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
  if (!motion) return;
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

const motionBtn = add('<button id="xmas-motion" class="xmas"></button>');
const showMotion = () => {
  motionBtn.textContent = motion ? "Motion: on" : "Motion: off";
  motionBtn.setAttribute("aria-pressed", motion);
};
showMotion();
motionBtn.onclick = () => {
  motion = !motion;
  root.classList.toggle("xmas-motion", motion);
  localStorage.setItem("xmas-motion", motion ? "on" : "off");
  showMotion();
};

function remount() {
  if (!style.isConnected) document.head.appendChild(style);
  root.classList.toggle("xmas-on", enabled);
  root.classList.toggle("xmas-motion", motion);
  for (const el of keep) if (el.parentNode !== document.body) document.body.appendChild(el);
}
document.addEventListener("astro:after-swap", remount);
document.addEventListener("astro:page-load", remount); // belt and braces: fires after every navigation
