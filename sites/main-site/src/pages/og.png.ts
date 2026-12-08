import type { APIRoute } from "astro";
import { serveOgImage } from "@utils/og-image";
// Inlined as a base64 data URI at build time, so a render doesn't fetch it from GitHub.
import backgroundUri from "@public/images/og-img-bg.png?inline";

// The query params the image is rendered from.
const PARAMS = ["title", "subtitle", "authors", "category"] as const;

export const GET: APIRoute = async ({ request, locals }) => {
    const searchParams = new URL(request.url).searchParams;
    const args: Partial<Record<(typeof PARAMS)[number], string>> = Object.fromEntries(
        PARAMS.filter((name) => searchParams.has(name)).map((name) => [name, searchParams.get(name)!]),
    );
    let subtitle = "";
    const authors = args.authors ? args.authors.split(",") : [];
    if (args.title !== undefined) {
        subtitle = args.subtitle
            ? args.subtitle?.indexOf(". ") !== -1
                ? args.subtitle.substring(0, args.subtitle.indexOf(". ") + 1)
                : args.subtitle
            : "";
        // shorten to max 104 chars including the title, which is counted double
        if (subtitle && subtitle.length + args.title.length * 2 > 104) {
            subtitle = subtitle.substring(0, 104 - args.title.length * 2);
            // shorten to last previous word
            subtitle = subtitle.substring(0, subtitle.lastIndexOf(" "));
        }
        // remove from emoji icons
        subtitle = subtitle.replace(/:[^:]*:$/, "");
    } else {
        args.title = "nf-core";
        args.subtitle = "A community effort to collect a curated set of analysis pipelines built using Nextflow.";
        subtitle = args.subtitle;
    }
    const html_string = `
    <div class="container"
        style="
        height: 100%;
        width: 100%;
        display: flex;
        flex-direction: column;
        align-items: center;
        justify-content: space-around;
        font-size: 32px;

        color: #F8F9FA;
        background-color: #212528;
        background-image: url('${backgroundUri}');">
            <div style="display: flex;
            width: 100%;
            height: 100%;
            box-sizing: border-box;
            flex-direction: column;
            align-items: flex-start;
            justify-content: space-around;
            padding-right: 26rem;
            padding-left: 2rem;
            padding-top: 9rem;
            padding-bottom: 0.5rem;">
                <div style="display: flex;flex-direction: column;">
                    <h1 style="margin-bottom: 1rem;
                        font-size: 64px;
                        font-weight: 700;
                        font-family: 'mavenpro';">
                        ${args.title}
                    </h1>
                    ${
                        args.subtitle === undefined || subtitle === ""
                            ? ""
                            : `<div style="font-weight: 400;font-family: 'inter'; text-wrap: balance;">${subtitle}</div>`
                    }
                </div>
                <div style="display: flex;flex-direction: column;align-items: flex-start;justify-content: space-between;">
                    <div
                        style="font-size: 28px;
                            border-bottom-left-radius: 18px;
                            border-bottom-right-radius: 18px;
                            border-top-left-radius: 18px;
                            border-top-right-radius: 18px;
                            font-weight: 400;
                            font-family: 'inter';
                            padding: 1rem;
                            padding-top: 0.5rem;
                            padding-bottom: 0.5rem;
                            background: #2c2c2c;
                            border: 4px solid #757575;">
                        ${args.category ? args.category : "nf-co.re"}
                    </div>
                    ${authors.length > 0 ? `<div style="display: flex;flex-direction: row;align-items: center;justify-content: flex-start; margin-top:1rem">Written by:${authors.map((author) => `<img  src="https://github.com/${author}.png?" style="margin-left:0.75rem" width="75" height="75"/>`).join("")}</div>` : ""}
                </div>
            </div>
    </div>`;

    return serveOgImage(request, locals.cfContext, { width: 1200, height: 630 }, html_string);
};

export const prerender = false;
