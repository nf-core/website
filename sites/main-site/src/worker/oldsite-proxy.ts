// Proxied rather than redirected: `nf-core pipelines launch` / `schema build` POST to these, which a 301 would break.

const OLDSITE_ORIGIN = "https://oldsite.nf-co.re";

const PREFIXES = ["/launch", "/pipeline_schema_builder", "/assets"];

export function isOldsitePath(pathname: string): boolean {
    return PREFIXES.some((prefix) => pathname === prefix || pathname.startsWith(prefix + "/"));
}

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
