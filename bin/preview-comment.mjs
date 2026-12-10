// The pull-request preview comment (see .github/workflows/preview-deploy.yml).
// Runs in that trusted workflow, on data it got from the GitHub API and its own uploads, never from
// the build. No API calls here: renderComment() is a pure function, so it can be tried out locally.
import { exactRoutePaths } from "./site-routes.mjs";

// Sites without an exact route to land on. "latest" exists for every pipeline, so this doesn't go stale.
const LANDING_OVERRIDES = { "pipeline-results": "/rnaseq/latest/results" };

/**
 * Where a site's preview link lands: its first exact route in the trusted sites/<site>/wrangler.jsonc
 * (e.g. nf-co.re/docs -> /docs), else "/".
 */
export function landingPath(site) {
    return LANDING_OVERRIDES[site] ?? exactRoutePaths(site)[0] ?? "/";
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
 * Each site's "<verb> <site>" job as { <site>: job }. Job names come from the PR's copy of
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
    // Like nf-co.re, every link goes through main-site's preview, which forwards the other sites' paths
    // to their previews from this run (or production, for sites this pull request didn't rebuild).
    // If main-site's upload failed, each site's own preview, where only that site's pages work.
    const throughMainSite = Boolean(uploads["main-site"]);
    const link = (site, path) =>
        `[${path}](${throughMainSite ? uploads["main-site"] : uploads[site]}${path === "/" ? "" : path})`;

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

    // Failures go above the fold, in an alert; everything that worked is folded into "Build details".
    const problems = sites.flatMap((site) => {
        if (builds[site]?.conclusion === "failure") return [`- **${site}**: [build failed](${builds[site].html_url})`];
        if (uploads[site] === null) {
            const log = deploys[site]?.html_url;
            return [`- **${site}**: ${log ? `[upload failed](${log})` : "upload failed"}`];
        }
        return [];
    });
    const failed = buildConclusion !== "success" || problems.length > 0;
    const alert = failed
        ? [
              "> [!CAUTION]",
              buildConclusion === "success"
                  ? "> Some previews couldn't be updated: they still show their previous deployment, if any."
                  : `> [Build failed](${buildRunUrl}): sites marked "not updated" still show their previous preview, if any.`,
              ...(problems.length ? [">", ...problems.map((p) => `> ${p}`)] : []),
              "",
          ]
        : [];

    // The changed pages, else each updated site's landing page.
    const pages = changedPages(files).filter((p) => uploads[p.site]);
    const targets = pages.length
        ? pages
        : sites.filter((site) => uploads[site]).map((site) => ({ site, path: landingPath(site) }));
    const previewLinks = targets.length
        ? [
              "| Preview links |",
              "| -- |",
              ...targets.slice(0, MAX_PAGES).map((p) => `| ${link(p.site, p.path)} |`),
              ...(targets.length > MAX_PAGES ? [`| … and ${targets.length - MAX_PAGES} more |`] : []),
              "",
          ]
        : [];

    const details = (summary, lines) => [
        `<details><summary>${summary}</summary>`,
        "",
        ...lines.map((line) => (line ? `> ${line}` : ">")),
        "",
        "</details>",
        "",
    ];

    return [
        // A bare SHA, which GitHub shortens and links to the commit.
        `### ${failed ? "❌" : "✅"} Website previews for ${sha}`,
        "",
        ...alert,
        ...previewLinks,
        ...(throughMainSite
            ? details("Links between sub-sites go through main-site's preview", [
                  "Like on nf-co.re, every link above opens main-site's preview, which forwards other sites' paths (e.g. `/docs`, `/<pipeline>/…`) to their previews from this run, or to nf-co.re for sites this pull request didn't change.",
              ])
            : details("Links between sub-sites don't work in these previews", [
                  "main-site's preview isn't available, so each link opens that site's own preview on its own `workers.dev` host, where links into another site (e.g. `/docs` from `pipelines`) give a 404. Open those on that site's preview instead.",
              ])),
        ...details("Build details", [
            buildConclusion === "success" ? `✅ [Build passed](${buildRunUrl})` : `❌ [Build failed](${buildRunUrl})`,
            "",
            "| Site | Build | Preview |",
            "| --- | --- | --- |",
            ...sites.map((site) => `| ${site} | ${buildCell(builds[site])} | ${previewCell(site)} |`),
            "",
            "Web previews are deleted when this pull request is closed.",
        ]),
    ].join("\n");
}
