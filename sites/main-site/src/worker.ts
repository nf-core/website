import { handle } from "@astrojs/cloudflare/handler";
import { forwardTarget } from "./worker/pipeline-routing";
import { handleLaunch, isLaunchPath } from "./worker/launch";
import { isOldsitePath, proxyToOldsite } from "./worker/oldsite-proxy";
import { handleSchemaBuilder, isSchemaBuilderPath } from "./worker/schema-builder";

// The service bindings, and on a pull-request preview (which has none) PREVIEW_ORIGINS from
// bin/preview-wrangler-config.mjs: binding -> origin of that site's Preview from the same run, or
// production for a site the pull request didn't rebuild.
type Env = Partial<Record<string, Fetcher>> & { PREVIEW_ORIGINS?: Record<string, string>; SCHEMA_BUILDS?: KVNamespace };

// `manual`: pass the target's redirects to the visitor instead of following them in the target Worker.
const FORWARD: RequestInit = { redirect: "manual" };

export default {
    async fetch(request, env, ctx) {
        const url = new URL(request.url);
        const api = isSchemaBuilderPath(url) ? handleSchemaBuilder : isLaunchPath(url) ? handleLaunch : null;
        if (api) {
            const response = await api(request, env.SCHEMA_BUILDS);
            if (response) return response;
            // The pages are static: rendering them via handle() would run it in workerd in dev, where satteri can't load.
            if (env.ASSETS) return env.ASSETS.fetch(request);
        }
        if (isOldsitePath(url.pathname)) return proxyToOldsite(request);

        const target = forwardTarget(url);
        if (target) {
            const service = env[target.binding];
            if (service) return service.fetch(new Request(target.url, request), FORWARD);

            const origin = env.PREVIEW_ORIGINS?.[target.binding];
            if (origin) {
                const previewUrl = new URL(target.url.pathname + target.url.search, origin);
                return fetch(new Request(previewUrl, request), FORWARD);
            }
        }
        return handle(request, env, ctx);
    },
} satisfies ExportedHandler<Env>;
