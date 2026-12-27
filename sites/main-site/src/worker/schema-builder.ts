// API behind `nf-core pipelines schema build`; see build-cache.ts for how the CLI uses it.
import { BuildCache, error, newId, NO_STORAGE, parseObject, savedResponse, type CachedBuild } from "./build-cache.ts";

const PATH = "/pipeline_schema_builder";
// nf-core/tools 3.2+ POSTs to the old host; the builder itself lives on nf-co.re.
const OLD_HOST = "oldsite.nf-co.re";

interface Build extends CachedBuild {
    schema: object;
}

const builds = new BuildCache<Build>({
    noun: "schema",
    prefix: "",
    ttlSeconds: 7 * 24 * 60 * 60,
    statuses: ["waiting_for_user", "web_builder_edited"],
});

export const isSchemaBuilderPath = (url: URL) => url.pathname === PATH || url.hostname === OLD_HOST;

/** Returns a response for API requests, or nothing to let the page be served. */
export async function handleSchemaBuilder(request: Request, kv?: KVNamespace): Promise<Response | undefined> {
    const url = new URL(request.url);
    if (url.hostname === OLD_HOST && request.method !== "POST") {
        return Response.redirect(`https://nf-co.re${url.pathname}${url.search}`, 301);
    }
    if (request.method === "POST") return post(request, url, kv);
    return builds.answerGet(request, url, kv);
}

async function post(request: Request, url: URL, kv?: KVNamespace): Promise<Response> {
    if (!kv) return error(NO_STORAGE);
    const form = await builds.readForm(request);
    if (form instanceof Response) return form;
    const text = form.get("schema");
    if (form.get("post_content") !== "json_schema" || typeof text !== "string") {
        return error("No schema received");
    }
    const schema = parseObject(text);
    if (!schema) return error("Schema must be a valid JSON object");

    // An existing build can be updated by its ID, but a client can't choose a new ID.
    const cacheId = form.get("cache_id");
    const id = cacheId === null ? newId() : String(cacheId);
    if (cacheId !== null) {
        const found = await builds.load(kv, id);
        if (found instanceof Response) return found;
    }
    const build: Build = { ...builds.readMeta(form), schema, expires: builds.expiryOf(id) };
    const failed = await builds.save(kv, id, build);

    const origin = url.hostname === OLD_HOST ? "https://nf-co.re" : url.origin;
    return failed ?? savedResponse(`${origin}${PATH}?id=${id}`, form.get("api") === "true");
}
