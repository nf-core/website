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

    // Help text can come from a shared build, so it's sanitised: natively, or with DOMPurify where that's missing.
    async function renderMarkdown(el: HTMLElement, text: string) {
        try {
            const { marked } = await import("marked");
            const html = await marked.parse(text);
            // The Sanitizer API isn't in this project's DOM types yet.
            const native = el as HTMLElement & { setHTML?: (html: string) => void };
            if (native.setHTML) native.setHTML(html);
            else el.innerHTML = (await import("dompurify")).default.sanitize(html);
        } catch (error) {
            console.error("Rendering the help text preview failed:", error);
            el.textContent = "The preview could not be loaded. Check your connection and try again.";
        }
    }

    // Two tabs: either arrow key switches, Home and End pick the first and last; selection follows focus.
    function onTabKeydown(e: KeyboardEvent) {
        if (e.key === "Home") preview = false;
        else if (e.key === "End") preview = true;
        else if (e.key === "ArrowLeft" || e.key === "ArrowRight") preview = !preview;
        else return;
        e.preventDefault();
        document.getElementById(preview ? "help-preview-tab" : "help-write-tab")?.focus();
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
            <div class="nav nav-tabs card-header-tabs" role="tablist" aria-label="Help text">
                <button
                    type="button"
                    class="nav-link"
                    class:active={!preview}
                    role="tab"
                    id="help-write-tab"
                    aria-selected={!preview}
                    tabindex={preview ? -1 : 0}
                    onclick={() => (preview = false)}
                    onkeydown={onTabKeydown}
                >
                    Write
                </button>
                <button
                    type="button"
                    class="nav-link"
                    class:active={preview}
                    role="tab"
                    id="help-preview-tab"
                    aria-selected={preview}
                    tabindex={preview ? 0 : -1}
                    onclick={() => (preview = true)}
                    onkeydown={onTabKeydown}
                >
                    Preview
                </button>
            </div>
        </div>
        <div
            class="card-body"
            role="tabpanel"
            aria-labelledby={preview ? "help-preview-tab" : "help-write-tab"}
            tabindex={preview ? 0 : undefined}
        >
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
                        <div class="rendered-help" {@attach (el) => void renderMarkdown(el, helpText)}></div>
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
