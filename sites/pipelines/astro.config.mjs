import baseConfig from "../../astro.config.base.mjs";
import icon from "astro-icon";
import { defineConfig } from "astro/config";
import pipelines_json from "./public/pipelines.json";

// Build redirects from pipelines data
let latestPipelineReleases = {};
pipelines_json.remote_workflows.map(
    (pipeline) => (latestPipelineReleases[pipeline.name] = `/${pipeline.name}/${pipeline.releases[0].tag_name}/`),
);

// https://astro.build/config
export default defineConfig({
    ...baseConfig,
    experimental: {
        ...baseConfig.experimental,
        // The 130 MB+ content store as a single file is JSON.stringify'd as one string, which aborts
        // Node 26 ("Zone Allocation failed").
        collectionStorage: "chunked",
    },
    redirects: {
        ...latestPipelineReleases,
    },
    integrations: [
        ...baseConfig.integrations.filter((i) => i.name !== "astro-icon"),
        icon({
            iconDir: "../main-site/src/icons",
            include: baseConfig.integrations.find((i) => i.name === "astro-icon")?.include,
        }),
    ],
});
