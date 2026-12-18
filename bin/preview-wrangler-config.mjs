#!/usr/bin/env node
// Writes the wrangler config for a pull-request preview of one sub-site.
//
// Usage: node bin/preview-wrangler-config.mjs <site> <dist-dir>   (prints JSON to stdout)
//        node bin/preview-wrangler-config.mjs <site> --name       (prints only the preview Worker's name)
//
// Runs in the privileged preview-deploy workflow, on a `dist/` built by an untrusted pull request.
// So nothing about the Worker's identity, bindings or settings comes from that build (in particular
// not the wrangler.json the Astro adapter generates into dist/, which can declare any binding in the
// account, e.g. production R2 buckets or D1 databases). Everything comes from the trusted
// sites/<site>/wrangler.jsonc on the default branch, restricted to an allow-list of fields, plus the
// paths of the built files. Previews also go to separate "<name>-preview" Workers, so they never
// share settings or secrets with the production Workers.
//
// For a site with service bindings (main-site), every binding becomes an entry of the PREVIEW_ORIGINS
// var, so the preview forwards over HTTP instead (see below why it has no bindings): to that site's
// Preview from this run if it uploads one, otherwise to production, since a site the pull request
// didn't rebuild is unchanged. The sites upload in parallel, so their Preview URLs are predicted from
// env vars set by preview-deploy.yml: PREVIEW_SITES (JSON list of the sites this run uploads), PR and
// WORKERS_SUBDOMAIN. The workflow warns if a site's actual Preview URL differs.
import { existsSync } from "node:fs";
import { join, resolve } from "node:path";
import { unstable_readConfig } from "wrangler";
import { siteOfWorker } from "./site-routes.mjs";

const [site, distArg] = process.argv.slice(2);
// A plain folder name (also what keeps $site shell-safe in the workflow) that has a trusted wrangler config.
const trustedConfig = resolve("sites", site ?? "", "wrangler.jsonc");
if (!/^[a-z0-9-]+$/.test(site ?? "") || !existsSync(trustedConfig) || !distArg) {
    console.error("usage: preview-wrangler-config.mjs <site with a sites/<site>/wrangler.jsonc> <dist-dir>|--name");
    process.exit(1);
}

const trusted = unstable_readConfig({ config: trustedConfig }, { hideWarnings: true });
const name = `${trusted.name}-preview`;
// For preview-cleanup.yml, which needs neither a build nor the env vars below.
if (distArg === "--name") {
    process.stdout.write(name + "\n");
    process.exit(0);
}

const dist = resolve(distArg);

// The Astro adapter writes static files to dist/client and, for sites with on-demand routes,
// the Worker bundle to dist/server/entry.mjs.
const clientDir = join(dist, "client");
const entry = join(dist, "server", "entry.mjs");
const hasWorker = existsSync(entry);

const PRODUCTION_ORIGIN = "https://nf-co.re";

// binding -> where it forwards, e.g. PIPELINES -> https://pr-1-nf-core-pipelines-preview.x.workers.dev
const origins = {};
if (trusted.services?.length) {
    const { PR: pr, WORKERS_SUBDOMAIN: subdomain, PREVIEW_SITES } = process.env;
    if (!/^\d+$/.test(pr ?? "") || !/^[a-z0-9-]+$/.test(subdomain ?? "")) {
        console.error(`${site} has service bindings: PR and WORKERS_SUBDOMAIN must be set`);
        process.exit(1);
    }
    const uploaded = new Set(JSON.parse(PREVIEW_SITES || "[]"));
    for (const { binding, service } of trusted.services) {
        origins[binding] = uploaded.has(siteOfWorker(service))
            ? `https://pr-${pr}-${service}-preview.${subdomain}.workers.dev`
            : PRODUCTION_ORIGIN;
    }
}

const config = {
    name,
    compatibility_date: trusted.compatibility_date,
    compatibility_flags: trusted.compatibility_flags,
    workers_dev: true,
    preview_urls: true,
    // `wrangler preview` refuses to run without a `previews` block (an empty one is enough). It holds
    // the Preview's bindings and runtime settings: top-level ones only apply to `wrangler deploy`,
    // which never runs for these Workers. No bindings: only observability and PREVIEW_ORIGINS.
    previews: {
        ...(trusted.observability && { observability: trusted.observability }),
        ...(Object.keys(origins).length > 0 && { vars: { PREVIEW_ORIGINS: origins } }),
    },
    assets: {
        directory: clientDir,
        ...(trusted.assets?.not_found_handling &&
            !hasWorker && { not_found_handling: trusted.assets.not_found_handling }),
        // The adapter's server entry reads static files through env.ASSETS.
        ...(hasWorker && { binding: "ASSETS" }),
        ...(hasWorker && trusted.assets?.run_worker_first && { run_worker_first: trusted.assets.run_worker_first }),
    },
    ...(hasWorker && {
        main: entry,
        // dist/server is already bundled by Astro: upload it as-is, never re-bundle or run it here.
        no_bundle: true,
        rules: [{ type: "ESModule", globs: ["**/*.js", "**/*.mjs"] }],
        // No service bindings (trusted.services is deliberately dropped). A binding reaches the target
        // Worker's deployed version, never this pull request's preview of it, so main-site's preview
        // would show production pipeline pages and hide the PR's changes. It would also make every
        // preview depend on the production Workers existing. A binding can't reach another Worker's
        // Preview either, so main-site's worker.ts fetches PREVIEW_ORIGINS over HTTP instead.
    }),
};

process.stdout.write(JSON.stringify(config, null, 2) + "\n");
