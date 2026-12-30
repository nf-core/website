import { appendFile } from "node:fs/promises";
import { basename, resolve } from "node:path";
import mdx from '@astrojs/mdx';
import cloudflare from '@astrojs/cloudflare';
import partytown from "@astrojs/partytown";
import sitemap from "@astrojs/sitemap";
import svelte from "@astrojs/svelte";
import yaml from "@rollup/plugin-yaml";
import { envField, fontProviders, svgoOptimizer } from "astro/config";
import markdownIntegration from "@mashehu/astropub-md";
import expressiveCode from "astro-expressive-code";
import icon from "astro-icon";
import { createEcConfig } from "./bin/satteri/expressive-code-config.ts";
import purgeFontAwesome from "./bin/purge-fontawesome.mjs";
import { createSatteriPluginSets, satteriSharedMarkdownConfig } from "./bin/satteri/markdownConfig.ts";

/**
 * Sends the build time as a response header instead of writing it into every page, so pages that
 * didn't change stay byte-identical between builds and Wrangler skips re-uploading them. Server-Timing,
 * because it's the one response header page JS can read for its own navigation (see BuildTimestamp.svelte).
 * BUILD_TIME (any Date-parsable value, e.g. the commit time) overrides the current time.
 */
function buildTimeHeader() {
    let clientDir;
    return {
        name: "build-time-header",
        hooks: {
            "astro:config:done": ({ config }) => {
                clientDir = config.build.client;
            },
            "astro:build:done": async () => {
                const time = new Date(process.env.BUILD_TIME || Date.now()).toISOString();
                // Appended: _headers may come from public/, and the Cloudflare adapter adds its own rule.
                await appendFile(new URL("./_headers", clientDir), `\n/*\n  Server-Timing: build;desc="${time}"\n`);
            },
        },
    };
}

/**
 * Base Astro configuration shared across all nf-core subsites.
 * Import this and spread it into defineConfig() along with site-specific overrides.
 */
export default {
    site: "https://nf-co.re/",
    output: "static",
    // Per-site build cache under the root node_modules, so CI can cache one path per site.
    cacheDir: resolve(process.cwd(), "../../node_modules/.astro", basename(process.cwd())),
    // Prerender in Node: satteri and sharp can't run in workerd. "compile" optimises images at
    // build time; the default ("cloudflare-binding") needs the Images binding.
    adapter: cloudflare({ prerenderEnvironment: "node", imageService: "compile" }),
    // Unused; otherwise the Cloudflare adapter adds a KV SESSION binding to every Worker.
    session: false,
    prefetch: false,
    env: {
        schema: {
            GITHUB_TOKEN: envField.string({
                context: "server",
                access: "secret",
                optional: false,
            }),
        },
    },
    fonts: [
        {
            provider: fontProviders.fontsource(),
            name: "Inter",
            cssVariable: "--font-inter",
            fallbacks: ["sans-serif"],
            weights: ["300 700"],
        },
        {
            provider: fontProviders.fontsource(),
            name: "Maven Pro",
            cssVariable: "--font-maven-pro",
            fallbacks: ["sans-serif"],
            weights: ["400 700"],
        },
    ],
    experimental: {
        svgOptimizer: svgoOptimizer(),
        incrementalBuild: true,
    },
    integrations: [
        svelte(),
        icon({
            include: {
                "file-icons": ["nextflow"],
                logos: [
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
                mdi: ["aws", "slack", "youtube", "hammer-wrench", "sprout"],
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
                    "question-16",
                    "book-16",
                ],
                "simple-icons": ["bluesky"],
            },
        }),
        sitemap(),
        partytown({
            config: {
                forward: ["dataLayer.push"],
            },
        }),
        expressiveCode(await createEcConfig()),
        mdx(),
        // The <Markdown> component renders through a standalone Sätteri call that
        // reads only shared.markdownConfig (set by this integration) — it does NOT
        // use Astro's `markdown` processor below.
        markdownIntegration(createSatteriPluginSets()),
        purgeFontAwesome(),
        buildTimeHeader(),
    ],
    build: {
        inlineStylesheets: "auto",
        format: "file",
        // Own asset folder per site: a shared `/_astro/*` could only be routed to one Worker.
        assets: `_astro-${basename(process.cwd())}`,
    },
    vite: {
        plugins: [yaml()],
        // @astrojs/svelte and @astrojs/svelte-renderer must be noExternal so the renderer
        // shares Svelte's server runtime with the compiled components. @astrojs/svelte-renderer
        // finds them by crawling the sub-site's package.json, but our deps live in the root
        // package.json, so it finds nothing. The renderer then loads svelte natively while
        // components get Vite's copy: two `ssr_context` instances, and dev SSR crashes with
        // "Cannot read properties of null (reading 'function')".
        ssr: {
            noExternal: [
                "@popperjs/core",
                "svelte-confetti",
                "@mashehu/astropub-md",
                "@astrojs/svelte",
                "@astrojs/svelte-renderer",
            ],
        },
        resolve: {
            preserveSymlinks: true,
            browser: true,
            noExternal: [
                "@popperjs/core",
                "svelte-confetti",
                "@mashehu/astropub-md",
                "@astrojs/svelte",
                "@astrojs/svelte-renderer",
            ],
            alias: {
                "@styles": resolve(process.cwd(), "../main-site/src/styles"),
            },
        },
        css: {
            preprocessorOptions: {
                scss: {
                    silenceDeprecations: [
                        "legacy-js-api",
                        "color-functions",
                        "global-builtin",
                        "import",
                        "if-function",
                    ],
                },
            },
        },
    },
    image: {
        domains: [
            "raw.githubusercontent.com",
            "unsplash.com",
            "avatars.githubusercontent.com",
            "github.com",
        ],
        service: {
            entrypoint: "astro/assets/services/sharp",
        },
        // Newsletter thumbnails are rendered from SVG headers too; ours are all committed, so safe.
        dangerouslyProcessSVG: true,
    },
    markdown: satteriSharedMarkdownConfig(),
};
