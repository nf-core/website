// Maps nf-co.re/<pipeline>/... URLs to the Worker that serves them. Worker routes can only
// wildcard the end of a path, so these can't be `routes` in the pipelines' wrangler.jsonc;
// main-site's Worker matches them and forwards over a service binding instead.
import pipelineNames from "../../public/pipeline_names.json";

export type Binding = "PIPELINES" | "PIPELINE_RESULTS";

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
// `/:pipeline/:version/*`, which would otherwise read "usage" or "results" as a version.
export const RULES: Rule[] = [
    rule("/:pipeline/usage/*", "PIPELINES", (g) => `/${g.pipeline}/latest/docs/usage/${g[0]}`),
    rule("/:pipeline/output/*", "PIPELINES", (g) => `/${g.pipeline}/latest/docs/output/${g[0]}`),
    rule("/:pipeline/docs/usage/*", "PIPELINES", (g) => `/${g.pipeline}/latest/docs/usage/${g[0]}`),
    rule("/:pipeline/docs/output/*", "PIPELINES", (g) => `/${g.pipeline}/latest/docs/output/${g[0]}`),
    rule("/:pipeline/parameters", "PIPELINES", (g) => `/${g.pipeline}/latest/parameters`),
    // `{/*}?`: also match the bare .../results, which would otherwise fall through to `/:pipeline/:version/*`.
    rule("/:pipeline/results{/*}?", "PIPELINE_RESULTS", (g) => `/${g.pipeline}/latest/results/${g[0] ?? ""}`),
    rule(
        "/:pipeline/:version/results{/*}?",
        "PIPELINE_RESULTS",
        (g) => `/${g.pipeline}/${g.version}/results/${g[0] ?? ""}`,
    ),
    rule(
        "/:pipeline/:version/docs/usage/usage/*",
        "PIPELINES",
        (g) => `/${g.pipeline}/${g.version}/docs/usage/${g[0]}`,
    ),
    rule(
        "/:pipeline/:version/docs/output/output/*",
        "PIPELINES",
        (g) => `/${g.pipeline}/${g.version}/docs/output/${g[0]}`,
    ),
    // Previously generated per pipeline in main-site's astro.config.mjs (`pipelineRedirects`).
    rule("/:pipeline/:version/*", "PIPELINES", (g) => `/${g.pipeline}/${g.version}/${g[0]}`),
    rule("/:pipeline{/}?", "PIPELINES", (g) => `/${g.pipeline}`),
];

export const PIPELINE_NAMES: ReadonlySet<string> = new Set(pipelineNames.pipeline);

/**
 * Returns where to forward `url`, or null to let main-site (Astro) handle it.
 */
export function forwardTarget(url: URL): { binding: Binding; url: URL } | null {
    const first = url.pathname.split("/")[1];
    if (!PIPELINE_NAMES.has(first)) return null;
    for (const rule of RULES) {
        const match = rule.pattern.exec({ pathname: url.pathname });
        if (!match) {
            continue;
        }
        const target = new URL(rule.to(match.pathname.groups), url);
        target.search = url.search;
        return { binding: rule.binding, url: target };
    }
    return null;
}
