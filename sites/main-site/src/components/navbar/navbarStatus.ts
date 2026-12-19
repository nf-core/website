/** [start, end] in milliseconds since the epoch. */
export type TimeWindow = [number, number];
export type NavbarStatus = Record<"blog" | "event", TimeWindow[]>;

const NAVBAR_STATUS_URL = "/navbar-status.json";

const EMPTY_STATUS: NavbarStatus = { blog: [], event: [] };

let statusPromise: Promise<NavbarStatus> | undefined;

export function getNavbarStatus(): Promise<NavbarStatus> {
    // Cache the promise so simultaneously mounting islands share one request. A failed fetch (e.g. `astro dev`
    // on a sub-site) shows no indicators.
    statusPromise ??= fetch(NAVBAR_STATUS_URL)
        .then((res) => (res.ok ? (res.json() as Promise<NavbarStatus>) : EMPTY_STATUS))
        .catch(() => EMPTY_STATUS);
    return statusPromise;
}

export const isActive = (windows: TimeWindow[], now = Date.now()) =>
    windows.some(([start, end]) => start < now && now < end);
