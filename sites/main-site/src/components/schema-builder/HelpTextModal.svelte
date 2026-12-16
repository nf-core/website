<script lang="ts">
    import { untrack } from "svelte";
    import Modal from "./Modal.svelte";
    import { findParam } from "./schema";
    import { builder } from "./store.svelte";

    let { id }: { id: string } = $props();

    let param = $derived(findParam(builder.schema, id)!);
    let helpText = $state(untrack(() => param.help_text ?? ""));
    let preview = $state(false);

    let dirty = $derived(helpText !== (param.help_text ?? ""));

    // Help text can come from a shared build, so the rendered HTML is sanitised before it is shown.
    async function renderMarkdown(text: string) {
        const [{ marked }, { default: DOMPurify }] = await Promise.all([import("marked"), import("dompurify")]);
        return DOMPurify.sanitize(await marked.parse(text));
    }

    function save() {
        if (helpText.length > 0) param.help_text = helpText;
        else delete param.help_text;
    }
</script>

<Modal size="xl" {dirty}>
    {#snippet header(titleId)}
        <h1 class="modal-title h4" id={titleId}>
            {#if param.title}{param.title}{:else}<span class="font-monospace">params.{id}</span>{/if}
        </h1>
    {/snippet}

    <label for="help-text-input" class="mb-2">
        Help text is used for generating documentation and is shown on demand for the command-line and web launch tools.
    </label>
    <div class="card">
        <div class="card-header">
            <ul class="nav nav-tabs card-header-tabs">
                <li class="nav-item">
                    <button class="nav-link" class:active={!preview} onclick={() => (preview = false)}>Write</button>
                </li>
                <li class="nav-item">
                    <button class="nav-link" class:active={preview} onclick={() => (preview = true)}>Preview</button>
                </li>
            </ul>
        </div>
        <div class="card-body">
            {#if !preview}
                <!-- svelte-ignore a11y_autofocus -->
                <textarea class="form-control" id="help-text-input" rows="5" bind:value={helpText} autofocus></textarea>
                <small class="form-text">
                    <i class="fab fa-markdown"></i>
                    <a href="https://www.markdownguide.org/cheat-sheet/" target="_blank">Markdown</a> is supported, but this
                    will be shown raw on the command line so please keep it simple.
                </small>
            {:else}
                <p>Command-line:</p>
                <pre class="p-3 rounded">{#if param.title}<strong>{param.title}</strong>{:else}<strong>--{id}</strong
                        >{/if}
{param.description ?? ""}
<span class="text-body-secondary">{helpText}</span></pre>
                <p>Website:</p>
                <div class="card">
                    <div class="card-body">
                        <h4 class="mt-0 pt-0">
                            {#if param.title}{param.title}{:else}<code>--{id}</code>{/if}
                            {#if param.fa_icon}<i class="{param.fa_icon} ms-3"></i>{/if}
                        </h4>
                        <p class="lead">{param.description ?? ""}</p>
                        <div class="rendered-help">
                            {#await renderMarkdown(helpText) then html}
                                {@html html}
                            {/await}
                        </div>
                    </div>
                </div>
            {/if}
        </div>
    </div>

    {#snippet footer(requestClose)}
        <button type="button" class="btn btn-secondary" onclick={requestClose}>Close</button>
        <button class="btn btn-primary" onclick={save}>Save</button>
    {/snippet}
</Modal>

<style lang="scss">
    pre {
        white-space: pre-wrap;
        background-color: var(--bs-tertiary-bg);
    }
    .nav-tabs button {
        background: none;
    }
    .rendered-help :global(table) {
        font-size: 0.875em;
        margin-bottom: 1rem;
    }
    .rendered-help :global(:is(th, td)) {
        border: 1px solid var(--bs-border-color);
        padding: 0.25rem 0.5rem;
    }
</style>
