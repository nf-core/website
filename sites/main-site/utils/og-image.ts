// Shared by og.png (Worker) and the newsletter header.png (Node prerender). satori + resvg come as wasm
// from @cf-wasm/og because sharp and harfbuzz's fs-loaded hb.wasm can't run in workerd.
// Fonts are inlined (`?inline`) rather than fetched per request; satori can't read woff2, so they are woff.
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

// Browser cache; the edge copy is handled by `serveOgImage`.
export const ogImageHeaders = {
    "Content-Type": "image/png",
    "Cache-Control": "public, max-age=31536000, immutable",
};

/**
 * Cache keys hash the markup plus this version (the Workers Cache API survives deploys). Bump it when
 * the PNGs change without the markup changing (fonts, an @cf-wasm/og upgrade), or old images keep being served.
 */
const RENDER_VERSION = "1";

/** Hex SHA-256 of `markup` and RENDER_VERSION: the cache key of the image rendered from it. */
export async function ogImageHash(markup: string): Promise<string> {
    const digest = await crypto.subtle.digest("SHA-256", new TextEncoder().encode(RENDER_VERSION + markup));
    return Buffer.from(digest).toString("hex");
}

/** Renders satori-compatible HTML to PNG bytes. */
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
    // Lets cache.serve() write after the response is sent; without it (`astro dev`) it renders every time.
    if (ctx) cache.setExecutionContext(ctx);
    const key = new URL(`${new URL(request.url).pathname}?h=${await ogImageHash(markup)}`, request.url);
    return cache.serve(
        key.toString(),
        async () => new Response(await renderOgImage(size, markup), { headers: ogImageHeaders }),
        { overwriteCacheControl: false },
    );
}
