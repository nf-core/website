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
import { createSatteriPluginSets, satteriSharedMarkdownConfig } from "./bin/satteri/markdownConfig.ts";

/**
 * Base Astro configuration shared across all nf-core subsites.
 * Import this and spread it into defineConfig() along with site-specific overrides.
 */
export default {
    site: "https://nf-co.re/",
    output: "static",
    // Each site's build cache (incremental build manifest, content data store, newsletter header PNGs)
    // lives under the root node_modules, so CI can cache one path per site: node_modules/.astro/<site>
    // (see .github/actions/build-site). Code that needs it reads `cacheDir` from astro:config/server.
    cacheDir: resolve(process.cwd(), "../../node_modules/.astro", basename(process.cwd())),
    // Prerender (SSG) in Node, not workerd: build-time code like satteri (native markdown
    // engine) and sharp can't run in workerd. Only on-demand routes are bundled for the Worker.
    // imageService "compile": optimise images with sharp during the (Node) build, serve them
    // as static files at runtime. The default ("cloudflare-binding") needs the Images binding.
    adapter: cloudflare({ prerenderEnvironment: "node", imageService: "compile" }),
    // No page uses Astro.session. Without this, the Cloudflare adapter enables KV-backed sessions and
    // adds a SESSION binding to every Worker, which wrangler then provisions as a KV namespace on deploy.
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
        expressiveCode(createEcConfig()),
        mdx(),
        // The <Markdown> component renders through a standalone Sätteri call that
        // reads only shared.markdownConfig (set by this integration) — it does NOT
        // use Astro's `markdown` processor below.
        markdownIntegration(createSatteriPluginSets()),
    ],
    build: {
        inlineStylesheets: "auto",
        format: "file",
        // All sub-sites share the nf-co.re origin (each Worker claims its paths via `routes` in its
        // wrangler.jsonc), so each needs its own asset folder: a single `/_astro/*` could only be
        // routed to one Worker. The matching `nf-co.re/_astro-<site>/*` route lives in wrangler.jsonc.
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
            "nf-core-docs.netlify.app",
            "nf-core-main-site.netlify.app",
        ],
        service: {
            entrypoint: "astro/assets/services/sharp",
        },
        // Newsletter emails crop every blog header image to a JPG thumbnail (utils/newsletter-content.ts),
        // including SVG ones. "Dangerous" refers to untrusted SVGs; ours are all committed to the repo.
        dangerouslyProcessSVG: true,
    },
    markdown: satteriSharedMarkdownConfig(),
};
