// Reads the sub-sites' Worker configs (sites/<site>/wrangler.jsonc), for build and preview scripts.
import { existsSync } from "node:fs";
import { join } from "node:path";
import { fileURLToPath } from "node:url";
import { unstable_readConfig } from "wrangler";

export const SITES_DIR = fileURLToPath(new URL("../sites/", import.meta.url));

/** The parsed wrangler config of sites/<site>, or null if `site` isn't a plain folder name with one. */
export function readSiteConfig(site) {
    const config = join(SITES_DIR, site, "wrangler.jsonc");
    if (!/^[a-z0-9-]+$/.test(site) || !existsSync(config)) return null;
    return unstable_readConfig({ config }, { hideWarnings: true });
}

/** A site's exact (wildcard-free) route paths in config order, e.g. nf-co.re/docs -> /docs. */
export function exactRoutePaths(site) {
    return (readSiteConfig(site)?.routes ?? [])
        .map((route) => (typeof route === "string" ? route : route.pattern))
        .filter((pattern) => !pattern.includes("*"))
        .map((pattern) => pattern.slice(pattern.indexOf("/")));
}
