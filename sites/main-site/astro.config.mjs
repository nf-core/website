import baseConfig from "../../astro.config.base.mjs";
import icon from "astro-icon";
import { defineConfig } from "astro/config";
import pipelines from "./public/pipelines.json";

// https://astro.build/config
export default defineConfig({
    ...baseConfig,
    vite: {
        ...baseConfig.vite,
        define: {
            ...baseConfig.vite?.define,
            // The Worker only needs the names from the catalogue used to generate pipeline pages.
            PIPELINE_ROUTE_NAMES: JSON.stringify(pipelines.remote_workflows.map(({ name }) => name)),
        },
        envPrefix: ["PUBLIC_"], // Remove GITHUB_ prefix to prevent token exposure
    },
    image: {
        ...baseConfig.image,
        domains: [
            ...baseConfig.image.domains,
            "nf-co.re",
            // Allow build-time optimisation/cropping of remote blog header images.
            "images.unsplash.com",
        ],
    },
    integrations: [
        ...baseConfig.integrations.filter((i) => i.name !== "astro-icon"),
        icon({
            include: {
                "file-icons": ["nextflow"],
                logos: [
                    "bluesky",
                    "twitter",
                    "mastodon-icon",
                    "slack-icon",
                    "aws",
                    "microsoft-azure",
                    "github-actions",
                    "youtube-icon",
                    "linkedin",
                ],
                fa: ["github"],
                "fa-brands": ["github"],
                mdi: [
                    "aws",
                    "linkedin",
                    "slack",
                    "youtube",
                    "cloud-outline",
                    "timeline-check-outline",
                    "book-information-variant",
                    "package-variant",
                    "progress-check",
                ],
                octicon: [
                    "chevron-right-16",
                    "git-pull-request-16",
                    "law-16",
                    "link-external-16",
                    "mortar-board-16",
                    "play-16",
                    "table-16",
                    "tasklist-16",
                    "terminal-16",
                    "tools-16",
                ],
                "simple-icons": ["bluesky"],
                ri: ["open-source-line"],
                "pepicons-print": ["t-shirt"],
                fluent: ["paint-brush-sparkle-24-filled"],
                bi: ["bag-heart-fill"],
            },
        }),
    ],
});
