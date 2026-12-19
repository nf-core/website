// Reads the sub-sites' Worker configs (sites/<site>/wrangler.jsonc), for build and preview scripts.
import { existsSync, readdirSync } from "node:fs";
import { join } from "node:path";
import { fileURLToPath } from "node:url";
import { unstable_readConfig } from "wrangler";

export const SITES_DIR = fileURLToPath(new URL("../sites/", import.meta.url));

const configs = new Map();

/** The parsed wrangler config of sites/<site>, or null if `site` isn't a plain folder name with one. Cached. */
export function readSiteConfig(site) {
    if (!configs.has(site)) {
        const config = join(SITES_DIR, site, "wrangler.jsonc");
        const valid = /^[a-z0-9-]+$/.test(site) && existsSync(config);
        configs.set(site, valid ? unstable_readConfig({ config }, { hideWarnings: true }) : null);
    }
    return configs.get(site);
}

const routePaths = (site) =>
    (readSiteConfig(site)?.routes ?? [])
        .map((route) => (typeof route === "string" ? route : route.pattern))
        .map((pattern) => pattern.slice(pattern.indexOf("/")));

/** A site's exact (wildcard-free) route paths in config order, e.g. nf-co.re/docs -> /docs. */
export function exactRoutePaths(site) {
    return routePaths(site).filter((path) => !path.includes("*"));
}

/** A site's wildcard routes as path prefixes, e.g. nf-co.re/docs/* -> /docs/. */
export function wildcardRoutePrefixes(site) {
    return routePaths(site)
        .filter((path) => path.endsWith("/*"))
        .map((path) => path.slice(0, -1));
}

let siteByWorker;

/** The sites/ folder whose wrangler config names Worker `name`, or undefined. */
export function siteOfWorker(name) {
    siteByWorker ??= new Map(
        readdirSync(SITES_DIR).flatMap((site) => {
            const config = readSiteConfig(site);
            return config ? [[config.name, site]] : [];
        }),
    );
    return siteByWorker.get(name);
}
