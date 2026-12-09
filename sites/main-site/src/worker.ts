import { handle } from "@astrojs/cloudflare/handler";
import { forwardTarget } from "./worker/pipeline-routing";
import { isOldsitePath, proxyToOldsite } from "./worker/oldsite-proxy";

// Optional: pull-request previews have no service bindings.
type Env = Partial<Record<string, Fetcher>>;

export default {
    async fetch(request, env, ctx) {
        const url = new URL(request.url);
        if (isOldsitePath(url.pathname)) return proxyToOldsite(request);

        const target = forwardTarget(url);
        if (target) {
            const service = env[target.binding];
            if (!service) {
                // Preview without bindings: say where the page lives instead of a silent 404.
                return new Response(
                    `${url.pathname} is served by the ${target.site} site (${target.url.pathname}).\n` +
                        `Open that path on the ${target.site} preview; previews don't forward between sites.\n`,
                    { status: 404, headers: { "content-type": "text/plain; charset=utf-8" } },
                );
            }
            // `manual`: pass the target's redirects to the visitor instead of following them in the target Worker.
            return service.fetch(new Request(target.url, request), { redirect: "manual" });
        }
        return handle(request, env, ctx);
    },
} satisfies ExportedHandler<Env>;
