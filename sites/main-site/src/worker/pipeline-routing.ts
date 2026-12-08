// Forwards per-pipeline paths and landing pages that miss the exact sub-site routes.
declare const PIPELINE_ROUTE_NAMES: string[];
/** Main-site's service bindings, built from the wrangler configs in astro.config.mjs (`subsiteServices`). */
declare const SUBSITE_SERVICES: Record<string, { site: string; landingPages: string[] }>;

/** The name of one of main-site's service bindings (`services` in its wrangler.jsonc). */
export type Binding = string;

const landingPages = new Map<string, Binding>(
    Object.entries(SUBSITE_SERVICES).flatMap(([binding, { landingPages }]) =>
        landingPages.map((path) => [path, binding] as const),
    ),
);

type Groups = Record<string, string | undefined>;

interface Rule {
    pattern: URLPattern;
    binding: Binding;
    /** Path on the target Worker. `groups["0"]` is the `*` splat. */
    to: (g: Groups) => string;
}

const rule = (pathname: string, binding: Binding, to: Rule["to"]): Rule => ({
    pattern: new URLPattern({ pathname }),
    binding,
    to,
});

// Order matters: first match wins, so the specific shortcuts must come before
// the version catch-all, which would otherwise read "usage" or "results" as a version.
export const RULES: Rule[] = [
    // /<pipeline>/usage, /<pipeline>/usage/..., /<pipeline>/docs/output/..., etc. `{/*}?` also
    // matches the bare /<pipeline>/usage, which no other rule would catch.
    rule(
        "/:pipeline{/docs}?/:kind(usage|output){/*}?",
        "PIPELINES",
        (g) => `/${g.pipeline}/latest/docs/${g.kind}${g[0] ? `/${g[0]}` : ""}`,
    ),
    rule("/:pipeline/parameters{/}?", "PIPELINES", (g) => `/${g.pipeline}/latest/parameters`),
    rule("/:pipeline/results{/*}?", "PIPELINE_RESULTS", (g) => `/${g.pipeline}/latest/results/${g[0] ?? ""}`),
    rule(
        "/:pipeline/:version/results{/*}?",
        "PIPELINE_RESULTS",
        (g) => `/${g.pipeline}/${g.version}/results/${g[0] ?? ""}`,
    ),
    // Doubled docs/usage/usage/... and docs/output/output/... paths.
    ...(["usage", "output"] as const).map((kind) =>
        rule(
            `/:pipeline/:version/docs/${kind}/${kind}/*`,
            "PIPELINES",
            (g) => `/${g.pipeline}/${g.version}/docs/${kind}/${g[0]}`,
        ),
    ),
    // Previously generated per pipeline in main-site's astro.config.mjs (`pipelineRedirects`).
    rule(
        "/:pipeline/:version{/*}?",
        "PIPELINES",
        (g) => `/${g.pipeline}/${g.version}${g[0] === undefined ? "" : `/${g[0]}`}`,
    ),
    rule("/:pipeline{/}?", "PIPELINES", (g) => `/${g.pipeline}`),
];

export const PIPELINE_NAMES: ReadonlySet<string> = new Set(PIPELINE_ROUTE_NAMES);

/** The sub-site folder behind a binding, e.g. "pipeline-results" for PIPELINE_RESULTS. */
function siteOf(binding: Binding): string {
    return SUBSITE_SERVICES[binding]?.site ?? binding;
}

/**
 * Returns where to forward `url`, or null to let main-site (Astro) handle it.
 */
export function forwardTarget(url: URL): { binding: Binding; site: string; url: URL } | null {
    const landingPath = url.pathname.replace(/\/$/, "");
    const landingBinding = landingPages.get(landingPath);
    if (landingBinding) {
        const target = new URL(url);
        target.pathname = landingPath;
        return { binding: landingBinding, site: siteOf(landingBinding), url: target };
    }

    const first = url.pathname.split("/")[1];
    if (!PIPELINE_NAMES.has(first)) return null;
    for (const rule of RULES) {
        const match = rule.pattern.exec({ pathname: url.pathname });
        if (!match) {
            continue;
        }
        const target = new URL(rule.to(match.pathname.groups), url);
        target.search = url.search;
        return { binding: rule.binding, site: siteOf(rule.binding), url: target };
    }
    return null;
}
