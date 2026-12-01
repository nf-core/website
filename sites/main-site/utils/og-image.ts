// Shared rendering for the on-demand PNG endpoints (og.png, newsletter header.png).
// Runs inside the Cloudflare Worker: satori + resvg come as wasm modules from @cf-wasm/og,
// because sharp (native addon) and harfbuzz's fs-loaded hb.wasm can't run in workerd.
// Fonts are inlined into the bundle with Vite's `?inline` (a base64 data URI) instead of
// being fetched on every request. Satori can't read woff2, so these are woff.
import { cache, render, type Font } from "@cf-wasm/og";
// @ts-ignore: no types
import { html } from "satori-html";
import mavenproDataUri from "@assets/fonts/og/maven-pro-700.woff?inline";
import interDataUri from "@assets/fonts/og/inter-400.woff?inline";

const decodeDataUri = (uri: string) => Buffer.from(uri.slice(uri.indexOf(",") + 1), "base64");

export const ogFonts: Font[] = [
    { name: "mavenpro", data: decodeDataUri(mavenproDataUri), weight: 700, style: "normal" },
    { name: "inter", data: decodeDataUri(interDataUri), weight: 400, style: "normal" },
];

// Browser cache. The edge copy is kept in the Workers Cache API by `serveOgImage` below.
export const ogImageHeaders = {
    "Content-Type": "image/png",
    "Cache-Control": "public, max-age=31536000, immutable",
};

/**
 * The Cache API key for a rendered image. Cached images survive deploys, so whatever this
 * returns decides when a changed template or font actually reaches social-media previews.
 */
function ogCacheKey(request: Request): string {
    const OG_TEMPLATE_VERSION = "1";
    const url = new URL(request.url);
    url.searchParams.set("v", OG_TEMPLATE_VERSION);
    return url.toString();
}

/** Renders satori-compatible HTML to a PNG response. Works in the Worker and in the Node prerender. */
export async function renderOgImage(size: { width: number; height: number }, markup: string): Promise<Response> {
    const { image } = await render(html(markup), { ...size, fonts: ogFonts }).asPng();
    return new Response(image, { headers: ogImageHeaders });
}

/**
 * Serves a PNG rendered from satori-compatible HTML, from the edge cache when possible.
 * `buildMarkup` only runs on a cache miss, so put expensive data loading inside it.
 */
export async function serveOgImage(
    request: Request,
    ctx: ExecutionContext | undefined,
    size: { width: number; height: number },
    buildMarkup: () => string | Promise<string>,
): Promise<Response> {
    // Lets cache.serve() write to the cache after the response is sent (ctx.waitUntil).
    // Without it (e.g. `astro dev`), it just renders every time.
    if (ctx) cache.setExecutionContext(ctx);
    return cache.serve(ogCacheKey(request), async () => renderOgImage(size, await buildMarkup()), {
        overwriteCacheControl: false,
    });
}
