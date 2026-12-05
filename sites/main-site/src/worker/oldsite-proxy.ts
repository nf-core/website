// Paths still served by the old PHP site, proxied so they keep their nf-co.re URLs: the launch and
// schema-builder tools (also used as an API by `nf-core pipelines launch` / `schema build`, which
// POST to them, so a 301 would break them) and the /assets/ CSS, JS and images their pages load.
// Cloudflare's _redirects can't rewrite (200) to another origin, so main-site's Worker fetches them.

export const OLDSITE_ORIGIN = "https://oldsite.nf-co.re";

const PREFIXES = ["/launch", "/pipeline_schema_builder", "/assets"];

/** True for /launch, /launch/..., etc., but not for e.g. /launcher. */
export function isOldsitePath(pathname: string): boolean {
    return PREFIXES.some((prefix) => pathname === prefix || pathname.startsWith(prefix + "/"));
}

/** Forwards `request` to the same path on oldsite and returns its response for nf-co.re. */
export async function proxyToOldsite(request: Request): Promise<Response> {
    const url = new URL(request.url);
    const target = new URL(url.pathname + url.search, OLDSITE_ORIGIN);

    const upstream = await fetch(new Request(target, request), { redirect: "manual" });
    const response = new Response(upstream.body, upstream);

    const location = response.headers.get("Location");
    if (location?.startsWith(OLDSITE_ORIGIN)) {
        response.headers.set("Location", location.slice(OLDSITE_ORIGIN.length));
    }

    return response;
}
