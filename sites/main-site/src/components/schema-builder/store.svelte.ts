import type { Schema } from "./schema";

export type ModalKind = "settings" | "help" | "move" | "icon";

export const builder = $state({
    id: "",
    expires: 0,
    schema: {} as Schema,
    modal: null as { kind: ModalKind; id: string } | null,
    finished: false,
});

export const openModal = (kind: ModalKind, id: string) => (builder.modal = { kind, id });

let lastSaved = "";
// Once the CLI may have the final schema, a later autosave must not reset its status.
let sentFinal = false;
let timer: ReturnType<typeof setTimeout> | undefined;
// Saves run one after another, so a late autosave can't overwrite the final status the CLI waits for.
let queue = Promise.resolve(true);

/** The schema as shown, sent and compared, so an edit only serialises it once. */
export const serialise = (schema: Schema) => JSON.stringify(schema, null, 4);

export function markSaved(schema: Schema) {
    lastSaved = serialise(schema);
}

function save(status: "waiting_for_user" | "web_builder_edited", schema: string): Promise<boolean> {
    queue = queue.then(async () => {
        const body = new URLSearchParams({
            post_content: "json_schema",
            version: "web_builder",
            status,
            api: "true",
            cache_id: builder.id,
            schema,
        });
        const response = await fetch("/pipeline_schema_builder", { method: "POST", body }).catch(() => null);
        const result = await response?.json().catch(() => null);
        if (result?.status !== "recieved") console.error("Saving the schema failed:", result);
        else lastSaved = schema;
        return result?.status === "recieved";
    });
    return queue;
}

/** Saves a changed schema a moment after the last edit, so the latest version can be resumed by its ID. */
export function autosave(schema: string) {
    clearTimeout(timer);
    if (sentFinal || schema === lastSaved) return;
    timer = setTimeout(() => save("waiting_for_user", schema), 2000);
}

/** Sends the final schema to the waiting `nf-core pipelines schema build`. */
export function finish(): Promise<boolean> {
    clearTimeout(timer);
    builder.finished = sentFinal = true;
    return save("web_builder_edited", serialise(builder.schema));
}
