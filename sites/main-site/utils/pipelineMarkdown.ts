import { createSatteriMarkdownProcessor } from "@astrojs/markdown-satteri";
import type { MarkdownHeading } from "astro";
import { getCollection, getEntry } from "astro:content";
import { createHash } from "node:crypto";
import { createSatteriPluginSets } from "@root/bin/satteri/markdownConfig.ts";
import { createGitHubMarkdownPlugin, trimGitHubReadme } from "@root/bin/satteri/mdast-github-markdown.ts";
import semver from "semver";

// The collection entries a pipeline page renders: its advisory banners (PipelinePageLayout) and the
// event embedded in its sidebar (PipelineSidebar). Shared with getPipelinePageCacheKey, so a page's
// build cache is invalidated by exactly the entries it shows.

export function getPipelineAdvisories(pipeline: string | undefined, tag: string | undefined) {
    const releaseVersion = semver.coerce(tag)?.version;
    return getCollection(
        "advisories",
        ({ data }) =>
            data.pipelines?.some((affected) =>
                typeof affected === "string"
                    ? affected === pipeline
                    : affected.name === pipeline &&
                      releaseVersion !== undefined &&
                      affected.versions.includes(releaseVersion),
            ) ?? false,
    );
}

export function getPipelineEvents(pipeline: string | undefined) {
    return getCollection("events", ({ data }) => data.embedAt === pipeline);
}

// Hash of the advisories and events a release's pages show, by "<pipeline>/<tag>". Shared by the
// release's README and every docs page, so each release scans the two collections once per build.
const shownEntriesHashes = new Map<string, Promise<string>>();

function shownEntriesHash(pipeline: string, tag: string): Promise<string> {
    const release = `${pipeline}/${tag}`;
    let hash = shownEntriesHashes.get(release);
    if (!hash) {
        hash = Promise.all([getPipelineAdvisories(pipeline, tag), getPipelineEvents(pipeline)]).then(
            ([advisories, events]) => {
                const shown = [...advisories, ...events].map(({ collection, id, digest }) => `${collection}/${id}:${digest}`);
                return createHash("sha256").update(JSON.stringify(shown.sort())).digest("hex");
            },
        );
        shownEntriesHashes.set(release, hash);
    }
    return hash;
}

export async function getPipelinePageCacheKey(pipeline: string, tag: string, file: string): Promise<string | undefined> {
    if (tag === "dev") return;

    // Missing files can be retried on the next build. Never cache their fallback pages.
    const entry = await getEntry("pipelines", `${pipeline}/${tag}/${file}`);
    if (!entry?.digest) return;

    // Release content is immutable, but the page's advisory banners and sidebar event can change.
    return `${tag}:${await shownEntriesHash(pipeline, tag)}:${entry.digest}`;
}

export async function renderPipelineMarkdown(
    body: string,
    repo: string,
    ref: string,
    parentDir: string,
    version: string,
): Promise<{ html: string; headings: MarkdownHeading[] }> {
    const { features, mdastPlugins, hastPlugins } = createSatteriPluginSets();
    // The processor is created per call: the GitHub URL rewriting is parameterised by
    // repo/ref, and the shared hast plugins carry per-document state. Creation is
    // cheap — satteri loads once and syntaxHighlight is off (satteri-expressive-code
    // renders the code blocks, with a shared Expressive Code engine).
    const processor = await createSatteriMarkdownProcessor({
        syntaxHighlight: false,
        features,
        mdastPlugins: [createGitHubMarkdownPlugin({ repo, ref, version, parentDirectory: parentDir }), ...mdastPlugins],
        hastPlugins,
    });
    const { code: html, metadata } = await processor.render(trimGitHubReadme(body));
    return { html, headings: (metadata?.headings ?? []) as MarkdownHeading[] };
}
