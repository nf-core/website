<script lang="ts">
    import * as icons from "file-icons-js";
    import { BUCKET_URL, type S3File } from "./s3";
    import { highlight } from "./highlight";
    import ExportButtons from "./ExportButtons.svelte";

    let { file }: { file: S3File } = $props();

    const IMAGES = ["png", "jpg", "jpeg", "gif", "svg"];
    const CODE = ["json", "yaml", "yml", "log", "txt", "csv", "tsv", "bed", "config", "nf"];
    const COMPRESSED = ["bam", "bai", "gz", "zip"];

    let extension = $derived(file.name.split(".").pop()?.toLowerCase() ?? "");
    let href = $derived(`${BUCKET_URL}/${file.key}`);
    let fileIcon = $derived(icons.getClass(file.name));
    let hasPreview = $derived([...IMAGES, ...CODE, "html", "pdf"].includes(extension));
    // Same limits as the old server-rendered preview.
    let tooBig = $derived(["csv", "tsv", "log", "txt"].includes(extension) ? file.size > 1000 : file.size > 5_500_000);

    let content = $state<string | null>(null);
    let highlighted = $state<string | null>(null);
    let failed = $state(false);
    let card: HTMLElement;

    $effect(() => {
        card?.scrollIntoView();
        if (!hasPreview || tooBig || IMAGES.includes(extension) || extension === "pdf") return;
        (async () => {
            try {
                const text = await fetch(href).then((r) => {
                    if (!r.ok) throw new Error(`HTTP ${r.status}`);
                    return r.text();
                });
                content = text;
                // Shiki escapes the file content, so its HTML output is safe to insert.
                if (CODE.includes(extension)) highlighted = await highlight(text, extension);
            } catch {
                failed = true;
            }
        })();
    });
</script>

<div id="file-preview" class="card mt-3" bind:this={card}>
    <div class="card-header d-flex flex-column flex-lg-row align-items-center">
        <span class="fs-bold d-flex align-items-center">
            {#if fileIcon}
                <span class={fileIcon + " file-icon me-2"}></span>
            {:else}
                <i class="fa-solid fa-file me-2"></i>
            {/if}
            {file.name}
        </span>
        <div class="ms-auto"><ExportButtons key={file.key} /></div>
    </div>

    {#if COMPRESSED.includes(extension)}
        <div class="alert alert-warning m-3">
            This file is compressed and cannot be previewed. You can download it and view it locally.
        </div>
    {:else if !hasPreview}
        <div class="alert alert-info m-3">
            No preview available for this file type. You can download it and view it locally.
        </div>
    {:else if tooBig}
        <div class="alert alert-info m-3">
            The file is too big to preview, please download it to inspect its contents.
        </div>
    {:else if failed}
        <div class="alert alert-danger m-3">Could not load the file. You can still download it.</div>
    {:else}
        <div class="card-body p-0">
            {#if IMAGES.includes(extension)}
                <div class="img-wrapper w-100"><img src={href} class="img-fluid" alt={file.name} /></div>
            {:else if extension === "pdf"}
                <object data={href} type="application/pdf" width="100%" height="1000px" title={file.name}>
                    <p class="p-3">You don't have a PDF plugin, but you can <a {href}>download the PDF file</a>.</p>
                </object>
            {:else if content === null}
                <div class="d-flex justify-content-center my-5">
                    <i class="text-success fa-regular fa-spinner-third fa-spin fa-3x" aria-label="Loading preview"></i>
                </div>
            {:else if extension === "html"}
                <iframe srcdoc={content} title={file.name} style="border:none;" width="100%" height="1000px"></iframe>
            {:else if highlighted}
                <div class="results-code">{@html highlighted}</div>
            {/if}
        </div>
    {/if}
</div>

<style lang="scss">
    @import "@styles/_variables.scss";

    .file-icon {
        vertical-align: middle;
    }
    .img-wrapper {
        background-color: $white;
    }
    // Shiki dual-theme output (defaultColor: false) only sets CSS variables; pick the set matching
    // Bootstrap's data-bs-theme, like the site's Expressive Code blocks do.
    .results-code :global(pre.shiki) {
        margin: 0;
        padding: 0.5rem 1rem;
        overflow-x: auto;
        background-color: var(--shiki-light-bg);
    }
    .results-code :global(pre.shiki span) {
        color: var(--shiki-light);
    }
    :global([data-bs-theme="dark"]) .results-code :global(pre.shiki) {
        background-color: var(--shiki-dark-bg);
    }
    :global([data-bs-theme="dark"]) .results-code :global(pre.shiki span) {
        color: var(--shiki-dark);
    }
</style>
