// The pull-request preview comment (see .github/workflows/preview-deploy.yml).
// Runs in that trusted workflow, on data it got from the GitHub API and its own uploads, never from
// the build. No API calls here: renderComment() is a pure function, so it can be tried out locally.
import { existsSync } from "node:fs";
import { fileURLToPath } from "node:url";
import { unstable_readConfig } from "wrangler";

// Sites without an exact route to land on. "latest" exists for every pipeline, so this doesn't go stale.
const LANDING_OVERRIDES = { "pipeline-results": "/rnaseq/latest/results" };

/**
 * Where a site's preview link lands: its first exact route in the trusted sites/<site>/wrangler.jsonc
 * (e.g. nf-co.re/docs -> /docs), else "/". A preview Worker only serves its own site, so the bare
 * workers.dev root of most sites is a 404.
 */
export function landingPath(site) {
    if (LANDING_OVERRIDES[site]) return LANDING_OVERRIDES[site];
    const config = fileURLToPath(new URL(`../sites/${site}/wrangler.jsonc`, import.meta.url));
    if (!/^[a-z0-9-]+$/.test(site) || !existsSync(config)) return "/";
    const { routes = [] } = unstable_readConfig({ config }, { hideWarnings: true });
    const route = routes.map((r) => (typeof r === "string" ? r : r.pattern)).find((p) => !p.includes("*"));
    return route ? route.slice(route.indexOf("/")) : "/";
}

// Content collections that become pages: repo folder -> [site, URL prefix] (the glob() bases in content.config.ts).
const COLLECTIONS = [
    ["sites/main-site/src/content/about/", "main-site", "/"],
    ["sites/main-site/src/content/advisories/", "main-site", "/advisories/"],
    ["sites/main-site/src/content/blog/", "main-site", "/blog/"],
    ["sites/main-site/src/content/events/", "main-site", "/events/"],
    ["sites/main-site/src/content/hackathon-projects/", "main-site", "/hackathon-projects/"],
    ["sites/main-site/src/content/special-interest-groups/", "main-site", "/special-interest-groups/"],
    ["sites/docs/src/content/docs/", "docs", "/docs/"],
];

// Close to github-slugger, which Astro uses for entry ids. At worst an odd file name gives a 404 link.
const slug = (segment) =>
    segment
        .toLowerCase()
        .replace(/[^\p{L}\p{N}\s_-]/gu, "")
        .replace(/\s/g, "-");

/** The preview page for one changed file, as { site, path }, or null when it isn't a content page. */
export function pageFor(file) {
    if (!/\.mdx?$/.test(file)) return null;
    for (const [dir, site, prefix] of COLLECTIONS) {
        if (!file.startsWith(dir)) continue;
        const segments = file
            .slice(dir.length)
            .replace(/\.mdx?$/, "")
            .split("/");
        // Like Astro's glob loader: "_" files are skipped, segments slugified, a trailing /index dropped.
        if (segments.some((s) => s.startsWith("_"))) return null;
        const id = segments
            .map(slug)
            .join("/")
            .replace(/(^|\/)index$/, "");
        return { site, path: prefix + id };
    }
    return null;
}

/** The pages changed by a pull request, from the GitHub API's list of its files. */
export function changedPages(files) {
    const pages = files
        .filter((f) => f.status !== "removed")
        .map((f) => pageFor(f.filename))
        .filter(Boolean);
    return [...new Map(pages.map((p) => [p.site + p.path, p])).values()];
}

/**
 * Each site's job from a run's jobs, as { <site>: job }: "Build <site>" in the "Preview build" run,
 * "Deploy <site>" in the "Preview deploy" run. Build job names come from the PR's copy of
 * preview-build.yml, so only a plain site name is accepted.
 */
export function siteJobs(jobs, verb) {
    const bySite = {};
    for (const job of jobs) {
        const site = new RegExp(`^${verb} ([a-z0-9-]+)$`).exec(job.name)?.[1];
        if (site) bySite[site] = job;
    }
    return bySite;
}

const MAX_PAGES = 20;

/**
 * The comment's Markdown.
 * @param {object} p
 * @param {string} p.sha            the built commit
 * @param {string} p.buildConclusion the "Preview build" run's conclusion
 * @param {string} p.buildRunUrl    link to that run
 * @param {Record<string, string | null>} p.uploads  per site: Preview URL, "" (none in wrangler's output) or null (failed)
 * @param {object[]} p.jobs         the build run's jobs (actions.listJobsForWorkflowRun)
 * @param {object[]} [p.deployJobs] the deploy run's own jobs, to link a failed upload's log
 * @param {object[]} p.files        the PR's files (pulls.listFiles)
 */
export function renderComment({ sha, buildConclusion, buildRunUrl, uploads, jobs, deployJobs = [], files }) {
    const builds = siteJobs(jobs, "Build");
    const deploys = siteJobs(deployJobs, "Deploy");
    const link = (site, path) => `[${path}](${uploads[site]}${path === "/" ? "" : path})`;

    const buildCell = (job) => {
        if (!job) return "–";
        if (job.conclusion === "success") return "✅";
        if (job.conclusion === "failure") return `❌ [failed](${job.html_url})`;
        return job.conclusion ?? job.status;
    };
    // Not deployed this time means the pr-<n> Preview still serves its last deployment, if there was one.
    const previewCell = (site) => {
        if (uploads[site]) return link(site, landingPath(site));
        if (uploads[site] === "") return "deployed, no Preview URL in wrangler output";
        if (uploads[site] === null) {
            const log = deploys[site]?.html_url;
            return log ? `❌ [upload failed](${log})` : "❌ upload failed";
        }
        return "not updated";
    };

    // main-site first, then the others alphabetically.
    const sites = [...new Set([...Object.keys(builds), ...Object.keys(uploads)])].sort(
        (a, b) => (b === "main-site") - (a === "main-site") || a.localeCompare(b),
    );

    const status =
        buildConclusion === "success"
            ? `✅ [Build passed](${buildRunUrl})`
            : `❌ [Build failed](${buildRunUrl}): sites marked "not updated" still show their previous preview, if any.`;

    const pages = changedPages(files).filter((p) => uploads[p.site]);
    const changed = pages.length
        ? [
              "**Changed pages**",
              "",
              ...pages.slice(0, MAX_PAGES).map((p) => `- ${link(p.site, p.path)}`),
              ...(pages.length > MAX_PAGES ? [`- … and ${pages.length - MAX_PAGES} more`] : []),
              "",
          ]
        : [];

    return [
        // A bare SHA, which GitHub shortens and links to the commit.
        `### Cloudflare previews for ${sha}`,
        "",
        status,
        "",
        ...changed,
        "| Site | Build | Preview |",
        "| --- | --- | --- |",
        ...sites.map((site) => `| ${site} | ${buildCell(builds[site])} | ${previewCell(site)} |`),
        "",
        "<details><summary>Links between sites don't work in previews</summary>",
        "",
        "Each preview is one site on its own workers.dev host, so a link into another site (e.g. /docs from main-site) 404s there; open it on that site's preview above.",
        "Per-pipeline pages (/&lt;pipeline&gt;/…) on main-site's preview answer with the path to open on the pipelines or pipeline-results preview instead.",
        "",
        "</details>",
        "",
        "<sub>The previews are deleted when this pull request is closed.</sub>",
    ].join("\n");
}
