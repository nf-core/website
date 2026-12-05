// Activity indicators in the navbar ("new post" badge, dots for ongoing events). The navbar is shared by every
// sub-site, but blog posts and events live in main-site, so main-site publishes their time windows as
// /navbar-status.json (src/pages/navbar-status.json.ts) and the indicators fetch it in the browser. That keeps
// the indicators current on sub-sites that weren't rebuilt, and the sub-sites don't need main-site's collections.

/** [start, end] in milliseconds since the epoch. */
export type TimeWindow = [number, number];
export type NavbarStatus = Record<"blog" | "event", TimeWindow[]>;

export const NAVBAR_STATUS_URL = "/navbar-status.json";

const EMPTY_STATUS: NavbarStatus = { blog: [], event: [] };

let statusPromise: Promise<NavbarStatus> | undefined;

/** The navbar status, fetched once per page however many indicators ask for it. */
export function getNavbarStatus(): Promise<NavbarStatus> {
    // Cache the promise, not the result, so islands that mount at the same time share one request. A failed
    // or non-OK fetch (e.g. `astro dev` on a sub-site, where only main-site serves the file) shows no indicators.
    statusPromise ??= fetch(NAVBAR_STATUS_URL)
        .then((res) => (res.ok ? (res.json() as Promise<NavbarStatus>) : EMPTY_STATUS))
        .catch(() => EMPTY_STATUS);
    return statusPromise;
}

export const isActive = (windows: TimeWindow[], now = Date.now()) =>
    windows.some(([start, end]) => start < now && now < end);
