// API behind `nf-core pipelines launch`; see build-cache.ts for how the CLI uses it.
import { BuildCache, error, newId, NO_STORAGE, parseObject, savedResponse, type CachedBuild } from "./build-cache.ts";
import type { Launch } from "../components/launch/params.ts";
import { areSafeFlags, isSafeCommand } from "../components/launch/shell.ts";
import type { Schema } from "../components/schema-builder/schema.ts";

const PATH = "/launch";

/** What nf-core/tools reads back once the status is `launch_params_complete`. */
type SavedLaunch = Launch & CachedBuild;

const builds = new BuildCache<SavedLaunch>({
    noun: "launch data",
    prefix: "launch:",
    // The page tells users how long their answers are kept.
    ttlSeconds: 14 * 24 * 60 * 60,
    statuses: ["waiting_for_user", "launch_params_complete"],
});

export const isLaunchPath = (url: URL) => url.pathname === PATH || url.pathname === `${PATH}/`;

/** Returns a response for API requests, or nothing to let the page be served. */
export async function handleLaunch(request: Request, kv?: KVNamespace): Promise<Response | undefined> {
    const url = new URL(request.url);
    if (request.method === "POST") return post(request, url, kv);
    const answer = await builds.answerGet(request, url, kv);
    if (answer) return answer;
    // The old site linked to /launch/?pipeline=...
    if (url.pathname !== PATH) return Response.redirect(`${url.origin}${PATH}${url.search}`, 301);
}

async function post(request: Request, url: URL, kv?: KVNamespace): Promise<Response> {
    if (!kv) return error(NO_STORAGE);
    const form = await builds.readForm(request);
    if (form instanceof Response) return form;

    const text = (key: string) => form.get(key)?.toString() ?? null;
    const nxf_flags = parseObject(text("nxf_flags") ?? "{}");
    const input_params = parseObject(text("input_params") ?? "{}");
    if (!nxf_flags || !input_params) return error("Flags and parameters must be valid JSON objects");
    if (!areSafeFlags(nxf_flags)) return error("Nextflow flags must not contain shell commands");
    const answers = { ...builds.readMeta(form), nxf_flags, input_params };

    let id: string;
    let launch: SavedLaunch;
    const kind = text("post_content");
    if (kind === "json_schema_launcher") {
        const schema = parseObject(text("schema") ?? "");
        if (!schema) return error("Schema must be a valid JSON object");
        const nextflow_cmd = text("nextflow_cmd");
        const pipeline = text("pipeline");
        const revision = text("revision");
        if (nextflow_cmd !== null && !isSafeCommand(nextflow_cmd, pipeline, revision)) {
            return error(
                "The Nextflow command must be `nextflow run <pipeline> [-r <revision>]`, without special characters",
            );
        }
        id = newId();
        launch = {
            ...answers,
            schema: schema as Schema,
            // Python's requests sends `True`.
            cli_launch: text("cli_launch")?.toLowerCase() === "true",
            nextflow_cmd,
            pipeline,
            revision,
            expires: builds.expiryOf(id),
        };
    } else if (kind === "json_schema_launcher_webform") {
        // The filled-in form only changes the answers, never what is being launched.
        id = text("cache_id") ?? "";
        const found = await builds.load(kv, id);
        if (found instanceof Response) return found;
        launch = { ...found, ...answers };
    } else {
        return error("No launch data received");
    }
    const failed = await builds.save(kv, id, launch);
    return failed ?? savedResponse(`${url.origin}${PATH}?id=${id}`, text("api") === "true");
}
