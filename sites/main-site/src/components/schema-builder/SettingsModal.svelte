<script lang="ts">
    import { untrack } from "svelte";
    import Modal from "./Modal.svelte";
    import { deleteItem, findParam, validateParam } from "./schema";
    import { builder } from "./store.svelte";
    import { reportError } from "./validity";

    let { id }: { id: string } = $props();

    let param = $derived(findParam(builder.schema, id)!);
    let numeric = $derived(param.type === "integer" || param.type === "number");
    let hasEnum = $derived(param.type !== "boolean" && param.type !== "object");
    let format = $state(untrack(() => param.format ?? ""));
    let warning = $state("");
    let dirty = $state(false);

    function save(e: SubmitEvent) {
        const formEl = e.target as HTMLFormElement;
        const form = new FormData(formEl);
        const field = (name: string) => String(form.get(name) ?? "").trim();
        const parseNumber = (name: string) => (field(name) === "" ? undefined : parseFloat(field(name)));
        // Keeps the modal open and reports the problem on the field, focusing it.
        const fail = (name: string, message: string) => {
            e.preventDefault();
            reportError(formEl.elements.namedItem(name) as HTMLInputElement, message);
        };
        let values = field("enum")
            .split("|")
            .map((v) => v.trim())
            .filter(Boolean) as (string | number)[];
        if (numeric) {
            values = values.map(Number);
            if (values.some((v) => Number.isNaN(v)))
                return fail("enum", 'Enumerated values have to be numeric for parameter types "integer" and "number".');
        }
        const [minimum, maximum] = [parseNumber("minimum"), parseNumber("maximum")];
        if (Number.isNaN(minimum)) return fail("minimum", "Minimum value must be numeric");
        if (Number.isNaN(maximum)) return fail("maximum", "Maximum value must be numeric");
        if (minimum !== undefined && maximum !== undefined && maximum <= minimum) {
            return fail("maximum", "Maximum value must be more than minimum");
        }

        const settings = {
            enum: values.length ? values : undefined,
            pattern: field("pattern") || undefined,
            format: field("format") || undefined,
            mimetype: field("mimetype") || undefined,
            schema: field("schema") || undefined,
            minimum,
            maximum,
        };
        for (const [key, value] of Object.entries(settings)) {
            // Only the fields shown for this type are in the form; leave the others alone.
            if (!form.has(key)) continue;
            if (value === undefined) delete param[key];
            else param[key] = value;
        }
        dirty = false;
        // Saved either way; stay open to say the default now conflicts, since it's edited in the row, not here.
        const invalid = validateParam(param);
        if (invalid) {
            e.preventDefault();
            warning = invalid;
        }
    }

    // Any edit counts as unsaved, and clears the warning from the last save.
    function oninput() {
        dirty = true;
        warning = "";
    }

    function remove() {
        // Close first so it doesn't re-render a deleted param; `id` reads builder.modal, so copy it.
        const target = id;
        builder.modal = null;
        deleteItem(builder.schema, target);
    }
</script>

<Modal {dirty}>
    {#snippet header(titleId)}
        <h1 class="modal-title h4" id={titleId}>
            {#if param.title}{param.title}{:else}<span class="font-monospace">params.{id}</span>{/if}
        </h1>
    {/snippet}

    <!-- Present before it has text, so screen readers announce the warning when it appears. -->
    <div role="alert">
        {#if warning}
            <div class="alert alert-warning">Saved, but: {warning}</div>
        {/if}
    </div>
    <form id="settings-form" method="dialog" onsubmit={save} {oninput}>
        {#if !hasEnum}
            <p class="text-body-secondary">No special settings available.</p>
        {:else}
            <div class="mb-3">
                <label class="form-label" for="settings-enum">Enumerated values</label>
                <input
                    class="form-control"
                    id="settings-enum"
                    name="enum"
                    placeholder="value_1|value_2|value_3"
                    value={param.enum?.join("|") ?? ""}
                />
                <small class="form-text">
                    List of values - input must match one of these. Separate with the pipe (<code>|</code>) character.
                    <a
                        href="https://json-schema.org/understanding-json-schema/reference/generic.html#enumerated-values"
                        target="_blank"
                        title="See help about JSON Schema enum"
                    >
                        <i class="fas fa-question-circle"></i>
                    </a>
                </small>
            </div>
        {/if}
        {#if param.type === "string"}
            <div class="mb-3">
                <label class="form-label" for="settings-pattern">Pattern</label>
                <input
                    class="form-control"
                    id="settings-pattern"
                    name="pattern"
                    placeholder="^\S+\.csv$"
                    value={param.pattern ?? ""}
                />
                <small class="form-text">
                    Regular expression, used to validate the input string
                    <a
                        href="https://json-schema.org/understanding-json-schema/reference/string.html#regular-expressions"
                        target="_blank"
                        title="See help about JSON schema regular expressions"
                    >
                        <i class="fas fa-question-circle"></i>
                    </a>
                </small>
            </div>
            <div class="mb-3">
                <label class="form-label" for="settings-format">Format</label>
                <select class="form-select" id="settings-format" name="format" bind:value={format}>
                    <option value="">-</option>
                    <option value="file-path">File path (must be a file)</option>
                    <option value="directory-path">Directory path (must be a directory)</option>
                    <option value="path">Path (can be a file or directory)</option>
                </select>
                <small class="form-text">Additional type information. Specify if a string should be a file path.</small>
            </div>
            {#if format === "file-path"}
                <div class="mb-3">
                    <label class="form-label" for="settings-mimetype">Mime type</label>
                    <input
                        class="form-control"
                        id="settings-mimetype"
                        name="mimetype"
                        placeholder="text/csv"
                        value={param.mimetype ?? ""}
                    />
                    <small class="form-text">
                        MIME type for file path. Setting this value informs downstream tools that this string is a file
                        path.
                        <a
                            href="https://developer.mozilla.org/en-US/docs/Web/HTTP/Basics_of_HTTP/MIME_types/Common_types"
                            target="_blank"
                            title="See a list of standard file MIME types"
                        >
                            <i class="fas fa-question-circle"></i>
                        </a>
                    </small>
                </div>
                <div class="mb-3">
                    <label class="form-label" for="settings-schema">File schema</label>
                    <input
                        class="form-control"
                        id="settings-schema"
                        name="schema"
                        placeholder="assets/{id}_schema.json"
                        value={param.schema ?? ""}
                    />
                    <small class="form-text">Path to JSON schema file used to validate the supplied file.</small>
                </div>
            {/if}
        {/if}
        {#if numeric}
            <div class="row">
                <div class="col-sm-6">
                    <label class="form-label" for="settings-minimum">Minimum</label>
                    <input
                        type="number"
                        step="any"
                        class="form-control"
                        id="settings-minimum"
                        name="minimum"
                        value={param.minimum ?? ""}
                    />
                </div>
                <div class="col-sm-6">
                    <label class="form-label" for="settings-maximum">Maximum</label>
                    <input
                        type="number"
                        step="any"
                        class="form-control"
                        id="settings-maximum"
                        name="maximum"
                        value={param.maximum ?? ""}
                    />
                </div>
            </div>
            <small class="form-text">
                Number that value must be less than / greater than or equal to
                <a
                    title="See help about JSON Schema numeric ranges"
                    href="https://json-schema.org/understanding-json-schema/reference/numeric.html#range"
                    target="_blank"
                >
                    <i class="fas fa-question-circle"></i>
                </a>
            </small>
        {/if}
    </form>

    {#snippet footer(requestClose)}
        <button class="btn btn-outline-danger me-auto" onclick={remove}>
            <i class="fas fa-trash-alt me-1"></i>
            {param.type === "object" ? "Delete group" : "Delete parameter"}
        </button>
        <button type="button" class="btn btn-secondary" onclick={requestClose}>Close</button>
        <button type="submit" form="settings-form" class="btn btn-primary">Save changes</button>
    {/snippet}
</Modal>
