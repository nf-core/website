import { defineCollection } from "astro:content";
import { z } from "astro/zod";
import type { AstroConfig } from "astro";
import type { Loader } from "astro/loaders";
import { readdirSync } from "node:fs";
import { join } from "node:path";
import { githubFileLoader } from "@utils/loaders";
import { octokit } from "@components/octokit.js";
import { advisories, blog, events } from "@utils/shared-collections";

// Fetch teams data for team sticker descriptions. Listing teams needs org read access, which the
// workflow token of preview builds doesn't have (GitHub answers 403 "Resource not accessible by
// integration"): build without the descriptions then, they are only shown in the sticker modal.
const fetchTeams = async () => {
    try {
        const { data } = await octokit.request("GET /orgs/{org}/teams", {
            org: "nf-core",
            headers: {
                "X-GitHub-Api-Version": "2022-11-28",
            },
        });
        return data;
    } catch (error) {
        // Any other 403 (e.g. a rate limit) and any other error still fails the build.
        const { status, message } = error as { status?: number; message?: string };
        if (status !== 403 || !message?.includes("Resource not accessible by integration")) throw error;
        console.warn("GITHUB_TOKEN can't list the nf-core teams: building without team sticker descriptions");
        return [];
    }
};
const teams = await fetchTeams();

const processPng = async (text: string, config: AstroConfig, filepath?: string) => {
    if (!filepath) {
        console.log("filepath is undefined");
        return {
            html: "",
            metadata: {},
        };
    }
    // skip template and preview images
    if (filepath.includes("-TEMPLATE-") || filepath.includes("-preview")) {
        console.log("skipping template or preview image", filepath);
        return {
            html: "",
            metadata: {},
        };
    }
    // Extract category and name from the file path
    const pathMatch = filepath.match(/^hexagon-stickers\/([^/]+)(?:\/([^/]+))?\/[^/]+\.png$/);
    if (!pathMatch) {
        return {
            html: "",
            metadata: {
                name: "unknown",
                category: "other",
                imageUrl: "",
                alt: "Unknown sticker",
                link: "https://nf-co.re",
                description: "Unknown sticker",
            },
        };
    }

    const [, category, subdir] = pathMatch;
    const name = subdir || category;
    const imageUrl = `https://raw.githubusercontent.com/nf-core/logos/master/${filepath}`;
    let description = subdir ? `${name} pipeline sticker` : "";
    if (category === "pipelines") {
        const response = await octokit.request("GET /repos/{owner}/{repo}", {
            owner: "nf-core",
            repo: name,
            headers: {
                "X-GitHub-Api-Version": "2022-11-28",
            },
        });
        description = response.data.description || description;
    }
    if (category === "teams") {
        description =
            teams.find(
                (team) => team.name === filepath.split("/").pop()?.replace("nf-core-", "").replace(".png", ""),
            )?.description || description;
    }

    return {
        html: "",
        metadata: {
            name,
            category,
            imageUrl,
            alt: `${name} sticker`,
            link: subdir ? `https://github.com/nf-core/${name}` : "https://nf-co.re",
            description,
        },
    };
};

// Dev-only: LOCAL_LOGOS=/path/to/nf-core/logos previews uncommitted stickers (served via public/logos symlink)
const localLoader = (root: string): Loader => ({
    name: "local-logos-loader",
    load: async ({ store, config }) => {
        store.clear();
        const files = (readdirSync(join(root, "hexagon-stickers"), { recursive: true }) as string[])
            .map((f) => `hexagon-stickers/${f}`)
            .filter((f) => /^hexagon-stickers\/.+\.png$/.test(f))
            .sort();
        for (const filepath of files) {
            const { metadata } = await processPng("", config, filepath);
            if (!metadata.name) continue;
            metadata.imageUrl = `/logos/${filepath}`;
            store.set({ id: filepath.replace(/\.png$/, ""), data: metadata, rendered: { html: "", metadata } });
        }
    },
});

const stickers = defineCollection({
    loader: process.env.LOCAL_LOGOS
        ? localLoader(process.env.LOCAL_LOGOS)
        : githubFileLoader({
              org: "nf-core",
              repo: "logos",
              ref: "master",
              path: /^hexagon-stickers\/.+\.png$/,
              getDates: false,
              processors: {
                  png: processPng,
              },
          }),
    schema: z.object({
        name: z.string(),
        category: z.string(),
        imageUrl: z.string(),
        alt: z.string(),
        link: z.url(),
        description: z.string(),
    }),
});

export const collections = {
    stickers,
    // Queried by the shared navbar and banners (see @utils/shared-collections).
    advisories,
    blog,
    events,
};
