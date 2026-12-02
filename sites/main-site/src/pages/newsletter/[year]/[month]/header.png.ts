import { createHash } from "node:crypto";
import { mkdir, readFile, writeFile } from "node:fs/promises";
import { join } from "node:path";
import { fileURLToPath } from "node:url";
import { cacheDir } from "astro:config/server";
import { ogImageHeaders, renderOgImage } from "@utils/og-image";
// Inlined as a base64 data URI at build time; satori needs image bytes, not a URL.
import logoUri from "@public/images/logo/nf-core-newsletter-darkbg.png?inline";
import type { APIRoute } from "astro";
import { getCollection } from "astro:content";
import pipelines_json from "@public/pipelines.json";
import { getNewsletterContentData } from "@utils/newsletter-content";
import { getNewsletterStaticPaths } from "@utils/newsletter";

// Prerendered: every month is known at build time, and keeping this route out of the Worker keeps
// astro:content (and with it the satteri markdown engine, which can't run in workerd) out of its bundle.
export async function getStaticPaths() {
    return getNewsletterStaticPaths(getCollection, pipelines_json.remote_workflows);
}

const TAGLINE = "The monthly nf-core community newsletter";

// Rendering takes ~600ms per image and past months never change, so PNGs from earlier builds are kept
// in the site's Astro cacheDir (restored in CI, see astro.config.base.mjs), named by a hash of their
// markup. Bump CACHE_VERSION when the output changes without the markup (fonts, @cf-wasm/og upgrade).
const CACHE_VERSION = "1";
const CACHE_DIR = join(fileURLToPath(cacheDir), "newsletter-headers");

// Logo is 2300x1000 (ratio 2.3); render at the card content width.
const LOGO_W = 1200;
const LOGO_H = Math.round(LOGO_W / 2.3);

export const GET: APIRoute = async ({ params }) => {
    const year = Number(params.year);
    const month = Number(params.month);

    // We only need the month name + preview summary; pass no proposals/images to
    // keep this lightweight (previewText doesn't depend on either).
    const pipelines = pipelines_json.remote_workflows;
    const data = await getNewsletterContentData(getCollection, pipelines, year, month, [], {});
    const date = `${data.monthName} ${data.year}`;
    const summary = data.previewText;

    const html_string = `
    <div style="display:flex;flex-direction:column;width:1920px;height:1080px;box-sizing:border-box;
        background-color:#212528;border-top:13px solid #22ae63;border-bottom:13px solid #22ae63;
        padding:77px 115px;font-family:'inter';">
        <div style="display:flex;width:100%;justify-content:space-between;align-items:flex-start;">
            <div style="font-family:'inter';font-size:45px;color:#aeb3ba;">${TAGLINE}</div>
            <div style="font-family:'mavenpro';font-weight:700;font-size:58px;color:#cfd3d8;">${date}</div>
        </div>
        <div style="display:flex;flex:1;flex-direction:column;align-items:center;justify-content:flex-start;">
            <img src="${logoUri}" style="display:block;width:${LOGO_W}px;height:${LOGO_H}px;margin-top:80px;" />
            <div style="margin-top:60px;font-family:'mavenpro';font-weight:700;font-size:61px;color:#22ae63;
                text-align:center;">${summary}</div>
        </div>
    </div>`;

    const file = join(CACHE_DIR, `${createHash("sha256").update(CACHE_VERSION + html_string).digest("hex")}.png`);
    const cached = await readFile(file).catch(() => null);
    if (cached) return new Response(cached, { headers: ogImageHeaders });

    const png = Buffer.from(await (await renderOgImage({ width: 1920, height: 1080 }, html_string)).arrayBuffer());
    await mkdir(CACHE_DIR, { recursive: true });
    await writeFile(file, png);
    return new Response(png, { headers: ogImageHeaders });
};
