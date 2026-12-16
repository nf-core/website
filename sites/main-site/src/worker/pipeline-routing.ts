// Forwards per-pipeline paths, and the sub-sites' own routes when they reach main-site anyway (in
// production Cloudflare routes those straight to the sub-site; on a preview everything lands here).
declare const PIPELINE_ROUTE_NAMES: string[];
declare const SUBSITE_SERVICES: Record<string, { site: string; landingPages: string[]; prefixes: string[] }>;

const landingPages = new Map<string, string>(
    Object.entries(SUBSITE_SERVICES).flatMap(([binding, { landingPages }]) =>
        landingPages.map((path) => [path, binding] as const),
    ),
);

// Wildcard routes such as /docs/ and /_astro-pipelines/.
const prefixes: [prefix: string, binding: string][] = Object.entries(SUBSITE_SERVICES).flatMap(
    ([binding, { prefixes }]) => prefixes.map((prefix) => [prefix, binding] as [string, string]),
);

type Groups = Record<string, string | undefined>;

interface Rule {
    pattern: URLPattern;
    binding: string;
    /** Path on the target Worker. `groups["0"]` is the `*` splat. */
    to: (g: Groups) => string;
}

const rule = (pathname: string, binding: string, to: Rule["to"]): Rule => ({
    pattern: new URLPattern({ pathname }),
    binding,
    to,
});

// Order matters: first match wins; the shortcuts must precede the version catch-all, which would read "usage" or "results" as a version.
const RULES: Rule[] = [
    // `{/*}?` also matches the bare /<pipeline>/usage.
    rule(
        "/:pipeline{/docs}?/:kind(usage|output){/*}?",
        "PIPELINES",
        (g) => `/${g.pipeline}/latest/docs/${g.kind}${g[0] ? `/${g[0]}` : ""}`,
    ),
    rule("/:pipeline/parameters{/}?", "PIPELINES", (g) => `/${g.pipeline}/latest/parameters`),
    rule("/:pipeline/results{/*}?", "PIPELINE_RESULTS", (g) => `/${g.pipeline}/latest/results/${g[0] ?? ""}`),
    // Slashless: in production pipeline-results' `/:version/results/*` 200 rewrite beats any `dev/results/*` redirect.
    rule("/:pipeline/dev/results{/*}?", "PIPELINE_RESULTS", (g) => `/${g.pipeline}/dev/results`),
    rule(
        "/:pipeline/:version/results{/*}?",
        "PIPELINE_RESULTS",
        (g) => `/${g.pipeline}/${g.version}/results/${g[0] ?? ""}`,
    ),
    // Doubled docs/usage/usage/... paths.
    ...(["usage", "output"] as const).map((kind) =>
        rule(
            `/:pipeline/:version/docs/${kind}/${kind}/*`,
            "PIPELINES",
            (g) => `/${g.pipeline}/${g.version}/docs/${kind}/${g[0]}`,
        ),
    ),
    rule(
        "/:pipeline/:version{/*}?",
        "PIPELINES",
        (g) => `/${g.pipeline}/${g.version}${g[0] === undefined ? "" : `/${g[0]}`}`,
    ),
    rule("/:pipeline{/}?", "PIPELINES", (g) => `/${g.pipeline}`),
];

const PIPELINE_NAMES: ReadonlySet<string> = new Set(PIPELINE_ROUTE_NAMES);

function siteOf(binding: string): string {
    return SUBSITE_SERVICES[binding]?.site ?? binding;
}

/** Where to forward `url`, or null to let main-site (Astro) handle it. */
export function forwardTarget(url: URL): { binding: string; site: string; url: URL } | null {
    const landingPath = url.pathname.replace(/\/$/, "");
    const landingBinding = landingPages.get(landingPath);
    if (landingBinding) {
        const target = new URL(url);
        target.pathname = landingPath;
        return { binding: landingBinding, site: siteOf(landingBinding), url: target };
    }

    const prefixBinding = prefixes.find(([prefix]) => url.pathname.startsWith(prefix))?.[1];
    if (prefixBinding) return { binding: prefixBinding, site: siteOf(prefixBinding), url: new URL(url) };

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
