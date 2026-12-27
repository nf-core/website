# AGENTS.md

This file provides guidance to AI coding agents (Claude Code and others) when working with code in this repository.

The source for **https://nf-co.re** — the nf-core community website. Built with **Astro 7** (static site generation), **Svelte 5** (interactive components) and **Bootstrap 5.3** (CSS), managed as **npm workspaces** with **Node 26** (the version CI uses), and deployed to **Cloudflare Workers**.

## Architecture

The repo is a **monorepo of independent Astro sites**, one per subdirectory of `sites/*`, each an npm workspace ([background blog post](https://nf-co.re/blog/2024/new-website-structure)):

- `main-site` — the apex `nf-co.re`: homepage, blog, events, community/governance pages, and shared components/layouts that other sites import.
- `docs` — documentation.
- `pipelines`, `modules-subworkflows`, `pipeline-results`, `configs`, `stickers` — data-driven sites that pull content from the **GitHub API** at build time.

You usually work on **one sub-site at a time**, not the whole repo.

Cross-cutting things that are non-obvious and worth knowing before editing build or deploy config:

- **Each sub-site is its own Cloudflare Worker**, configured in `sites/<site>/wrangler.jsonc` and built with the `@astrojs/cloudflare` adapter (shared settings in `astro.config.base.mjs`). All of them serve the same `nf-co.re` origin: each Worker claims its URL paths with `routes` in its `wrangler.jsonc` (e.g. `nf-co.re/docs/*`), and Cloudflare sends a request to the most specific matching route. `main-site` has the catch-all `nf-co.re/*`.
- **Per-pipeline URLs go through main-site's Worker.** Worker routes can only wildcard the end of a path, so `/<pipeline>/...` can't be a route of the `pipelines` Worker. Instead main-site's custom Worker entry (`sites/main-site/src/worker.ts`) matches them in `src/worker/pipeline-routing.ts` and forwards them over **service bindings** to the `pipelines` / `pipeline-results` Workers. It also forwards requests for every bound sub-site's own routes (the routes in its `wrangler.jsonc`, read at build time in main-site's `astro.config.mjs`) that reach it anyway, e.g. on a pull-request preview, where there are no bindings and it fetches the other sites' Previews from the same run over HTTP instead, or production for sites the pull request didn't rebuild (`PREVIEW_ORIGINS`). It also answers the APIs that nf-core/tools uses at the same URLs as the `/launch` and `/pipeline_schema_builder` pages (`src/worker/launch.ts` and `schema-builder.ts`, stored in KV), and proxies the old PHP site's `/assets` in `src/worker/oldsite-proxy.ts`.
- **Redirects live with the Worker that owns the path.** Each site's `public/_redirects` only sees requests routed to that Worker, so e.g. `/docs/*` redirects are in `sites/docs/public/_redirects`, not main-site's. Cloudflare's `_redirects` can't rewrite (200) to another origin or Worker; that's what the Worker code above is for.
- **Each site has its own asset folder.** `build.assets` is `_astro-<site>` (derived from the folder name in `astro.config.base.mjs`), and each `wrangler.jsonc` has the matching `nf-co.re/_astro-<site>/*` route. A single shared `/_astro/` could only be routed to one Worker. Everything is same-origin, so no CORS is needed.
- **Pages are prerendered in Node, not in the Worker** (`prerenderEnvironment: "node"`, images optimized at build time with `imageService: "compile"`). Only on-demand routes (`prerender = false`, e.g. main-site's `og.png`) run in workerd, so they can't use native Node modules such as sharp or the satteri markdown engine.
- **Some shared components query main-site's collections.** `PipelineSidebar` reads `events` and `PipelinePageLayout` reads `advisories`, so the sub-sites rendering them (`pipelines`, `pipeline-results`) re-export those from `sites/main-site/utils/shared-collections.ts` in their `src/content.config.ts`. Without that the component silently gets an empty collection. Re-export only what is queried, since every entry's MDX gets bundled into the sub-site build. The navbar's "new post" and event indicators don't use collections: they fetch main-site's `/navbar-status.json` in the browser.

Shared build logic lives in `bin/` (Astro/remark/rehype plugins, deploy helper scripts, and the scripts that generate the machine-readable `public/pipelines.json` and `public/components.json` catalogues). Common Astro config is in `astro.config.base.mjs`, extended by each sub-site.

## Deployment

Deploys run in GitHub Actions, not on Cloudflare's build servers:

- **Production:** `.github/workflows/deploy-cloudflare.yml` runs on pushes to `main`. `dorny/paths-filter` picks the sub-sites affected by the changed files, using the per-site path lists in `.github/site-filters.yml` (shared code rebuilds all of them), each is built and deployed with `wrangler deploy` (`.github/actions/deploy-site`), and `main-site` is always deployed, last.
- **Pull-request previews** are split into two workflows for security: `preview-build.yml` builds the changed sites with the pull request's code and no secrets, and `preview-deploy.yml` (a trusted `workflow_run`) uploads those builds, one matrix job per site, as preview versions of separate `<name>-preview` Workers and comments the links. `preview-test.yml` then runs main-site's Playwright tests against its Preview, and `preview-cleanup.yml` deletes the Previews when the pull request closes; deploy and cleanup share a per-branch `concurrency` queue so they never overlap. The preview `wrangler` config comes from `bin/preview-wrangler-config.mjs` on the default branch, never from the build.

Adding a sub-site therefore needs a `wrangler.jsonc` (with the `_astro-<site>/*` route and its page routes), a service binding to it in main-site's `wrangler.jsonc` `services`, and an entry in `.github/site-filters.yml` (with `*shared`, its folder and any data file it is built from).

## Development

```sh
npm install --workspaces                 # install dependencies for all sub-sites
npm run dev --workspace sites/main-site  # dev server for one sub-site (astro dev)
npm run build --workspace sites/docs     # production build for one sub-site
npm run test-all                         # Playwright tests across all sub-sites
npm run generate-types                   # regenerate Worker types (wrangler types) after editing a wrangler.jsonc
```

Tests are **Playwright** (`npm run test --workspace sites/<name>`, or `npx playwright test <file>` within a sub-site for a single test).

**GitHub token:** the data-driven sub-sites (`pipelines`, `pipeline-results`, `configs`, `modules-subworkflows`, `stickers`) hit the GitHub API during the build. Add a `.env` at the repo root with a `GITHUB_TOKEN` (a personal access token with `public_repo` scope) to avoid rate limits.

## Content & contribution guides

See [`README.md`](README.md) for step-by-step instructions and examples on adding content, including: adding a blog post, event, security advisory, or announcement banner; updating the JSON files; adding a new sub-site to the monorepo; the file structure; and the blog post style/contribution guidelines.
