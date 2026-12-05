import { createSatteriMarkdownProcessor } from "@astrojs/markdown-satteri";
import type { MarkdownHeading } from "astro";
import { getCollection } from "astro:content";
import { createHash } from "node:crypto";
import { createSatteriPluginSets } from "@root/bin/satteri/markdownConfig.ts";
import { createGitHubMarkdownPlugin, trimGitHubReadme } from "@root/bin/satteri/mdast-github-markdown.ts";

export async function getPipelinePageContentHash(): Promise<string> {
    // Release content is immutable, but advisory banners and sidebar events can change.
    const collections = await Promise.all([getCollection("advisories"), getCollection("events")]);
    const entries = collections.flat().map(({ collection, id, digest }) => `${collection}/${id}:${digest}`);
    return createHash("sha256").update(JSON.stringify(entries.sort())).digest("hex");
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
