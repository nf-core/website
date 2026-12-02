// Custom Worker entrypoint for main-site (`main` in wrangler.jsonc). Static assets are matched
// before this runs; it proxies the remaining old-site tools, forwards per-pipeline URLs to the
// pipelines Workers and hands everything else to Astro.
import { handle } from "@astrojs/cloudflare/handler";
import { forwardTarget, type Binding } from "./worker/pipeline-routing";
import { isOldsitePath, proxyToOldsite } from "./worker/oldsite-proxy";

// Optional: pull-request previews have no service bindings (see bin/preview-wrangler-config.mjs).
type Env = Partial<Record<Binding, Fetcher>>;

export default {
    async fetch(request, env, ctx) {
        const url = new URL(request.url);
        if (isOldsitePath(url.pathname)) return proxyToOldsite(request);

        const target = forwardTarget(url);
        if (target) {
            const service = env[target.binding];
            if (!service) {
                // Preview without bindings: say where the page lives instead of a silent 404.
                const site = target.binding === "PIPELINES" ? "pipelines" : "pipeline-results";
                return new Response(
                    `${url.pathname} is served by the ${site} site (${target.url.pathname}).\n` +
                        `Open that path on the ${site} preview; previews don't forward between sites.\n`,
                    { status: 404, headers: { "content-type": "text/plain; charset=utf-8" } },
                );
            }
            // Copying `request` keeps method, headers and body; only the URL changes. `manual` hands
            // the target's redirects (e.g. its `_redirects` rules) back to the visitor instead of
            // following them inside the target Worker, where main-site paths don't exist.
            return service.fetch(new Request(target.url, request), { redirect: "manual" });
        }
        return handle(request, env, ctx);
    },
} satisfies ExportedHandler<Env>;
