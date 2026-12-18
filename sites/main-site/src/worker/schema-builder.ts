// API behind `nf-core pipelines schema build`: the CLI POSTs its schema, the user edits it at `web_url`,
// and the CLI polls `api_url` until the status is `web_builder_edited`. nf-core/tools checks these
// field names and values, including the "recieved" typo, so they must not change.

const PATH = "/pipeline_schema_builder";
// nf-core/tools 3.2+ POSTs to the old host; the builder itself lives on nf-co.re.
const OLD_HOST = "oldsite.nf-co.re";
const TTL_SECONDS = 7 * 24 * 60 * 60;
const MAX_SCHEMA_LENGTH = 1024 * 1024;
const ID_RE = /^\d{10}_[0-9a-f]{32}$/;
const STATUSES = ["waiting_for_user", "web_builder_edited"];

interface Build {
    status: string;
    version: string | null;
    schema: object;
    expires: number;
}

export const isSchemaBuilderPath = (url: URL) => url.pathname === PATH || url.hostname === OLD_HOST;

const json = (body: object) =>
    Response.json(body, { headers: { "Cache-Control": "no-store", "X-Content-Type-Options": "nosniff" } });
const error = (message: string) => json({ status: "error", message });

const newId = () =>
    `${Math.floor(Date.now() / 1000)}_${Array.from(crypto.getRandomValues(new Uint8Array(16)), (b) =>
        b.toString(16).padStart(2, "0"),
    ).join("")}`;

/** Returns a response for API requests, or nothing to let the page be served. */
export async function handleSchemaBuilder(request: Request, kv?: KVNamespace): Promise<Response | undefined> {
    const url = new URL(request.url);
    if (url.hostname === OLD_HOST && request.method !== "POST") {
        return Response.redirect(`https://nf-co.re${url.pathname}${url.search}`, 301);
    }
    if (request.method === "POST") return post(request, url, kv);
    if (request.method === "GET" && url.searchParams.get("api") === "true" && url.searchParams.has("id")) {
        return get(url.searchParams.get("id")!, kv);
    }
}

async function post(request: Request, url: URL, kv?: KVNamespace): Promise<Response> {
    if (!kv) return error("Schema builder storage is not configured");
    if (Number(request.headers.get("Content-Length")) > MAX_SCHEMA_LENGTH * 2) return error("Schema is too large");
    const form = await request.formData().catch(() => null);
    const text = form?.get("schema");
    if (!form || form.get("post_content") !== "json_schema" || typeof text !== "string") {
        return error("No schema received");
    }
    if (text.length > MAX_SCHEMA_LENGTH) return error("Schema is too large");
    let schema: unknown;
    try {
        schema = JSON.parse(text);
    } catch {
        return error("Schema is not valid JSON");
    }
    if (!schema || typeof schema !== "object" || Array.isArray(schema)) return error("Schema must be a JSON object");

    // An existing build can be updated by its ID, but a client can't choose a new ID.
    const cacheId = form.get("cache_id");
    const id = cacheId === null ? newId() : String(cacheId);
    if (cacheId !== null) {
        const found = await load(id, kv);
        if (found.status === "error") return json(found);
    }
    const expires = Number(id.slice(0, 10)) + TTL_SECONDS;
    const status = String(form.get("status"));
    const build: Build = {
        status: STATUSES.includes(status) ? status : "waiting_for_user",
        version: form.get("version")?.toString().slice(0, 100) ?? null,
        schema,
        expires,
    };
    const put = () => kv.put(id, JSON.stringify(build), { expiration: expires });
    // KV allows one write per second per key; a save can follow an autosave that closely.
    await put().catch(() => new Promise((resolve) => setTimeout(resolve, 1000)).then(put));

    const origin = url.hostname === OLD_HOST ? "https://nf-co.re" : url.origin;
    const webUrl = `${origin}${PATH}?id=${id}`;
    if (form.get("api") === "true") return json({ status: "recieved", web_url: webUrl, api_url: `${webUrl}&api=true` });
    return Response.redirect(webUrl, 303);
}

async function get(id: string, kv?: KVNamespace): Promise<Response> {
    if (!kv) return error("Schema builder storage is not configured");
    // The whole build, not just the status: the builder page loads the schema from here too.
    return json(await load(id, kv));
}

async function load(id: string, kv: KVNamespace): Promise<Build | { status: "error"; message: string }> {
    if (!ID_RE.test(id)) return { status: "error", message: `JSON Build cache ID looks wrong: ${id}` };
    // Expired entries can outlive their `expiration` for a short while.
    const build = await kv.get<Build>(id, "json");
    if (!build || build.expires * 1000 < Date.now() + 60_000) {
        return { status: "error", message: `JSON Build cache not found or expired: ${id}` };
    }
    return build;
}
