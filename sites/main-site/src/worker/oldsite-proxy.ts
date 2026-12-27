// Files of the old site that are still linked to, such as images in old posts.

const OLDSITE_ORIGIN = "https://oldsite.nf-co.re";

const PREFIX = "/assets";

export function isOldsitePath(pathname: string): boolean {
    return pathname === PREFIX || pathname.startsWith(PREFIX + "/");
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
