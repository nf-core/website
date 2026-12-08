// Shared rendering for the PNG endpoints: og.png, rendered on demand in the Cloudflare Worker,
// and the newsletter header.png, prerendered in Node. satori + resvg come as wasm modules from
// @cf-wasm/og, because sharp (native addon) and harfbuzz's fs-loaded hb.wasm can't run in workerd.
// Fonts are inlined into the bundle with Vite's `?inline` (a base64 data URI) instead of
// being fetched on every request. Satori can't read woff2, so these are woff.
import { cache, render, type Font } from "@cf-wasm/og";
// @ts-ignore: no types
import { html } from "satori-html";
import mavenproDataUri from "@assets/fonts/og/maven-pro-700.woff?inline";
import interDataUri from "@assets/fonts/og/inter-400.woff?inline";

const decodeDataUri = (uri: string) => Buffer.from(uri.slice(uri.indexOf(",") + 1), "base64");

const ogFonts: Font[] = [
    { name: "mavenpro", data: decodeDataUri(mavenproDataUri), weight: 700, style: "normal" },
    { name: "inter", data: decodeDataUri(interDataUri), weight: 400, style: "normal" },
];

// Browser cache. The edge copy is kept in the Workers Cache API by `serveOgImage` below.
export const ogImageHeaders = {
    "Content-Type": "image/png",
    "Cache-Control": "public, max-age=31536000, immutable",
};

/**
 * Rendered images are cached by a hash of their markup plus this version: og.png in the Workers
 * Cache API, which survives deploys, and the prerendered newsletter headers in the build cache.
 * A changed template changes the markup by itself; bump this when the PNGs change without it
 * (fonts, an @cf-wasm/og upgrade), or the old images keep being served.
 */
const RENDER_VERSION = "1";

/** Hex SHA-256 of `markup` and RENDER_VERSION: the cache key of the image rendered from it. */
export async function ogImageHash(markup: string): Promise<string> {
    const digest = await crypto.subtle.digest("SHA-256", new TextEncoder().encode(RENDER_VERSION + markup));
    return Buffer.from(digest).toString("hex");
}

/** Renders satori-compatible HTML to PNG bytes. Works in the Worker and in the Node prerender. */
export async function renderOgImage(size: { width: number; height: number }, markup: string): Promise<Uint8Array<ArrayBuffer>> {
    const { image } = await render(html(markup), { ...size, fonts: ogFonts }).asPng();
    return image;
}

/**
 * Serves a PNG rendered from satori-compatible HTML, from the edge cache when possible.
 * The cache key is a hash of the markup, so reordered or unused query params share one entry.
 */
export async function serveOgImage(
    request: Request,
    ctx: ExecutionContext | undefined,
    size: { width: number; height: number },
    markup: string,
): Promise<Response> {
    // Lets cache.serve() write to the cache after the response is sent (ctx.waitUntil).
    // Without it (e.g. `astro dev`), it just renders every time.
    if (ctx) cache.setExecutionContext(ctx);
    const key = new URL(`${new URL(request.url).pathname}?h=${await ogImageHash(markup)}`, request.url);
    return cache.serve(
        key.toString(),
        async () => new Response(await renderOgImage(size, markup), { headers: ogImageHeaders }),
        { overwriteCacheControl: false },
    );
}
