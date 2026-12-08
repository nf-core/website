import baseConfig from "../../astro.config.base.mjs";
import icon from "astro-icon";
import { defineConfig } from "astro/config";
import { existsSync, readdirSync } from "node:fs";
import { join } from "node:path";
import { fileURLToPath } from "node:url";
import { unstable_readConfig } from "wrangler";
import pipelines from "./public/pipelines.json";

/**
 * For each of main-site's service bindings: the sub-site folder it reaches and that sub-site's
 * landing pages (its exact, non-wildcard routes), for src/worker/pipeline-routing.ts. Read from the
 * wrangler configs so main-site's `services` and each sub-site's `routes` stay the only lists of them.
 */
function subsiteServices() {
    const sitesDir = fileURLToPath(new URL("..", import.meta.url));
    const readConfig = (site) =>
        unstable_readConfig({ config: join(sitesDir, site, "wrangler.jsonc") }, { hideWarnings: true });
    const siteByWorker = new Map(
        readdirSync(sitesDir)
            .filter((site) => existsSync(join(sitesDir, site, "wrangler.jsonc")))
            .map((site) => [readConfig(site).name, site]),
    );

    const services = {};
    for (const { binding, service } of readConfig("main-site").services) {
        const site = siteByWorker.get(service);
        if (!site) throw new Error(`main-site binding ${binding}: no sites/*/wrangler.jsonc names Worker ${service}`);
        const paths = readConfig(site)
            .routes.map((route) => (typeof route === "string" ? route : route.pattern))
            .filter((pattern) => !pattern.endsWith("*"))
            .map((pattern) => pattern.slice(pattern.indexOf("/")).replace(/(.)\/$/, "$1"));
        services[binding] = { site, landingPages: [...new Set(paths)] };
    }
    return services;
}

// https://astro.build/config
export default defineConfig({
    ...baseConfig,
    vite: {
        ...baseConfig.vite,
        define: {
            ...baseConfig.vite?.define,
            // The Worker only needs the names from the catalogue used to generate pipeline pages.
            PIPELINE_ROUTE_NAMES: JSON.stringify(pipelines.remote_workflows.map(({ name }) => name)),
            SUBSITE_SERVICES: JSON.stringify(subsiteServices()),
        },
        envPrefix: ["PUBLIC_"], // Remove GITHUB_ prefix to prevent token exposure
    },
    image: {
        ...baseConfig.image,
        domains: [
            ...baseConfig.image.domains,
            "nf-co.re",
            // Allow build-time optimisation/cropping of remote blog header images.
            "images.unsplash.com",
        ],
    },
    integrations: [
        ...baseConfig.integrations.filter((i) => i.name !== "astro-icon"),
        icon({
            include: {
                "file-icons": ["nextflow"],
                logos: [
                    "bluesky",
                    "twitter",
                    "mastodon-icon",
                    "slack-icon",
                    "aws",
                    "microsoft-azure",
                    "github-actions",
                    "youtube-icon",
                    "linkedin",
                ],
                fa: ["github"],
                "fa-brands": ["github"],
                mdi: [
                    "aws",
                    "linkedin",
                    "slack",
                    "youtube",
                    "cloud-outline",
                    "timeline-check-outline",
                    "book-information-variant",
                    "package-variant",
                    "progress-check",
                ],
                octicon: [
                    "chevron-right-16",
                    "git-pull-request-16",
                    "law-16",
                    "link-external-16",
                    "mortar-board-16",
                    "play-16",
                    "table-16",
                    "tasklist-16",
                    "terminal-16",
                    "tools-16",
                ],
                "simple-icons": ["bluesky"],
                ri: ["open-source-line"],
                "pepicons-print": ["t-shirt"],
                fluent: ["paint-brush-sparkle-24-filled"],
                bi: ["bag-heart-fill"],
            },
        }),
    ],
});
