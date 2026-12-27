// Shared by the APIs behind `nf-core pipelines schema build` and `nf-core pipelines launch`: the CLI
// POSTs a build, the user edits it at `web_url`, and the CLI polls `api_url` until its status changes.
// nf-core/tools checks these field names and values, including the "recieved" typo, so they must not change.

const MAX_LENGTH = 1024 * 1024;
const ID_RE = /^\d{10}_[0-9a-f]{32}$/;

export interface CachedBuild {
    status: string;
    version: string | null;
    expires: number;
}

const json = (body: object) =>
    Response.json(body, { headers: { "Cache-Control": "no-store", "X-Content-Type-Options": "nosniff" } });
export const error = (message: string) => json({ status: "error", message });
export const NO_STORAGE = "Build storage is not configured";

export const newId = () =>
    `${Math.floor(Date.now() / 1000)}_${Array.from(crypto.getRandomValues(new Uint8Array(16)), (b) =>
        b.toString(16).padStart(2, "0"),
    ).join("")}`;

/** The parsed value if `text` is a JSON object, otherwise nothing. */
export function parseObject(text: string): Record<string, unknown> | undefined {
    try {
        const value = JSON.parse(text);
        if (value && typeof value === "object" && !Array.isArray(value)) return value;
    } catch {
        // Not JSON: same answer as for any other non-object.
    }
}

interface Options<T extends CachedBuild> {
    /** What the tool sends, for error messages. */
    noun: string;
    /** Keeps the tools' builds apart in the KV namespace they share. */
    prefix: string;
    ttlSeconds: number;
    /** The first one is the default. */
    statuses: T["status"][];
}

/** One tool's builds. */
export class BuildCache<T extends CachedBuild> {
    private readonly options: Options<T>;

    constructor(options: Options<T>) {
        this.options = options;
    }

    /** Builds expire a fixed time after their ID was made, however often they are saved. */
    expiryOf(id: string): number {
        return Number(id.slice(0, 10)) + this.options.ttlSeconds;
    }

    /** The status and tools version sent with a build. */
    readMeta(form: FormData): { status: T["status"]; version: string | null } {
        const { statuses } = this.options;
        const sent = form.get("status");
        return {
            status: statuses.find((status) => status === sent) ?? statuses[0],
            version: form.get("version")?.toString().slice(0, 100) ?? null,
        };
    }

    /** The build, or the error response to answer with. */
    async load(kv: KVNamespace, id: string): Promise<T | Response> {
        if (!ID_RE.test(id)) return error(`JSON Build cache ID looks wrong: ${id}`);
        // Expired entries can outlive their `expiration` for a short while.
        const build = await kv.get<T>(this.options.prefix + id, "json");
        if (!build || build.expires * 1000 < Date.now() + 60_000) {
            return error(`JSON Build cache not found or expired: ${id}`);
        }
        return build;
    }

    /** The posted form, or the error response to answer with. */
    async readForm(request: Request): Promise<FormData | Response> {
        // Form encoding can make a build longer than what is saved.
        if (Number(request.headers.get("Content-Length")) > MAX_LENGTH * 2) return this.tooLarge();
        return request.formData().catch(() => error(`No ${this.options.noun} received`));
    }

    /** Returns the error response to answer with if the build is too large to save. */
    async save(kv: KVNamespace, id: string, build: T): Promise<Response | undefined> {
        const text = JSON.stringify(build);
        if (text.length > MAX_LENGTH) return this.tooLarge();
        const put = () => kv.put(this.options.prefix + id, text, { expiration: this.expiryOf(id) });
        // KV allows one write per second per key, and two saves can follow each other that closely.
        await put().catch(() => new Promise((resolve) => setTimeout(resolve, 1000)).then(put));
    }

    private tooLarge() {
        return error(`The ${this.options.noun} is too large`);
    }

    /** Answers `GET ?id=...&api=true`, or returns nothing for any other request. */
    async answerGet(request: Request, url: URL, kv?: KVNamespace): Promise<Response | undefined> {
        const id = url.searchParams.get("id");
        if (request.method !== "GET" || url.searchParams.get("api") !== "true" || id === null) return;
        if (!kv) return error(NO_STORAGE);
        // The whole build, not just the status: the web page loads it from here too.
        const found = await this.load(kv, id);
        return found instanceof Response ? found : json(found);
    }
}

/** Answers a POST: the URLs as JSON for the CLI and page scripts, a redirect for a plain form. */
export function savedResponse(webUrl: string, api: boolean): Response {
    if (api) return json({ status: "recieved", web_url: webUrl, api_url: `${webUrl}&api=true` });
    return Response.redirect(webUrl, 303);
}
