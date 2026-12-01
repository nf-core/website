// Custom Worker entrypoint for main-site (`main` in wrangler.jsonc). Static assets are matched
// before this runs; it proxies the remaining old-site tools, forwards per-pipeline URLs to the
// pipelines Workers and hands everything else to Astro.
import { handle } from "@astrojs/cloudflare/handler";
import { forwardTarget, type Binding } from "./worker/pipeline-routing";
import { isOldsitePath, proxyToOldsite } from "./worker/oldsite-proxy";

type Env = Record<Binding, Fetcher>;

export default {
    async fetch(request, env, ctx) {
        const url = new URL(request.url);
        if (isOldsitePath(url.pathname)) return proxyToOldsite(request);

        const target = forwardTarget(url);
        if (target) {
            // Copying `request` keeps method, headers and body; only the URL changes.
            return env[target.binding].fetch(new Request(target.url, request));
        }
        return handle(request, env, ctx);
    },
} satisfies ExportedHandler<Env>;
