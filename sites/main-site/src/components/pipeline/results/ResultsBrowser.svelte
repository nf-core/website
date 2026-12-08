<script lang="ts">
    // Browses a release's AWS full-test results in the browser. The page around it is prerendered
    // once per release; every deeper URL (/<pipeline>/<version>/results/<s3 prefix>) is rewritten to
    // that page in pipeline-results' public/_redirects, so the S3 prefix is read from the URL here.
    import { onMount } from "svelte";
    import * as icons from "file-icons-js";
    import "file-icons-js/css/style.css";
    import { formatDistanceToNow } from "date-fns";
    import prettyBytes from "pretty-bytes";
    import { BUCKET, listFolder, type S3Listing } from "./s3";
    import ExportButtons from "./ExportButtons.svelte";
    import ResultsFilePreview from "./ResultsFilePreview.svelte";

    interface Props {
        pipeline: string;
        /** Commit SHA of the release; its results live under <pipeline>/results-<sha>/. */
        sha: string;
        /** Page URL of this release's results, e.g. /rnaseq/3.14.0/results/ */
        baseUrl: string;
    }
    let { pipeline, sha, baseUrl }: Props = $props();

    let prefix = $state("");
    let listing = $state<S3Listing | null>(null);
    let error = $state<string | null>(null);
    let selectedName = $state<string | null>(null);

    let parts = $derived(prefix.split("/").filter(Boolean));
    let selectedFile = $derived(listing?.files.find((f) => f.name === selectedName));
    const folderUrl = (depth: number) => baseUrl + parts.slice(0, depth).join("/") + "/";

    onMount(async () => {
        // The S3 prefix follows the `results` segment, at index 3 in this page's URL and its
        // /<pipeline>/latest/results/ alias, at 2 in /<pipeline>/results/ (aliases: main-site's
        // src/worker/pipeline-routing.ts). Searching from 2 skips a pipeline named "results".
        const segments = location.pathname.split("/");
        const resultsAt = segments.indexOf("results", 2);
        let rel = resultsAt === -1 ? "" : segments.slice(resultsAt + 1).join("/");
        if (!rel.endsWith("/")) rel += "/";

        // A saved alias can contain a prefix for a different release after latest moves.
        const releaseRoot = `${pipeline}/results-${sha}/`;
        if (!rel.startsWith(releaseRoot)) rel = releaseRoot;

        const canonicalPath = baseUrl + rel;
        if (location.pathname !== canonicalPath) {
            history.replaceState(null, "", canonicalPath + location.search + location.hash);
        }
        prefix = decodeURIComponent(rel);
        selectedName = new URLSearchParams(location.search).get("file");
        try {
            listing = await listFolder(prefix);
        } catch (e) {
            error = e instanceof Error ? e.message : String(e);
        }
    });
</script>

<div class="mt-3">
    {#if error}
        <div class="alert alert-danger mt-3" role="alert">
            <h4 class="text-danger">Could not load the results</h4>
            <p class="mb-0">{error}</p>
        </div>
    {:else if !listing}
        <div class="d-flex justify-content-center my-5">
            <i class="text-success fa-regular fa-spinner-third fa-spin fa-3x" aria-label="Loading results"></i>
        </div>
    {:else if listing.folders.length === 0 && listing.files.length === 0}
        <div class="alert alert-warning mt-3" role="alert">
            <h4 class="text-warning">No AWS results found!</h4>
            <p>
                It seems like there is not yet any AWS results for this version of {pipeline}. Please check newer
                releases of this pipeline.
            </p>
        </div>
    {:else}
        <nav aria-label="breadcrumb">
            <ol class="breadcrumb">
                <li class="breadcrumb-item"><span><i class="fa-brands fa-aws me-2"></i>{BUCKET}</span></li>
                <li class="breadcrumb-item"><span>{pipeline}</span></li>
                {#each parts.slice(1, -1) as part, i}
                    <li class="breadcrumb-item"><a href={folderUrl(i + 2)}>{part}</a></li>
                {/each}
                <li class="breadcrumb-item active"><span>{parts.at(-1)}/</span></li>
            </ol>
        </nav>
        <div class="file-browser list-group">
            <li class="list-group-item fw-bold">
                <div class="row">
                    <span class="col">Name</span>
                    <span class="col">Last Modified</span>
                    <span class="col-1 text-end">Size</span>
                    <span class="col"></span>
                </div>
            </li>
            {#if parts.length > 2}
                <a href={folderUrl(parts.length - 1)} class="list-group-item list-group-item-action">
                    <i class="fa-regular fa-folder-open me-2"></i>..
                </a>
            {/if}
            {#each listing.folders as folder (folder.prefix)}
                <a href={baseUrl + folder.prefix} class="list-group-item list-group-item-action">
                    <i class="fa-solid fa-folder me-2"></i>{folder.name}
                </a>
            {/each}
            {#each listing.files as file (file.key)}
                {@const fileIcon = icons.getClass(file.name)}
                <span class="list-group-item list-group-item-action">
                    <div class="row align-items-center">
                        <div class="col overflow-x-scroll">
                            <a href={"?file=" + encodeURIComponent(file.name)} class="text-decoration-none text-nowrap">
                                {#if fileIcon}
                                    <span class={fileIcon + " file-icon me-2"}></span>
                                {:else}
                                    <i class="fa-regular fa-file me-2"></i>
                                {/if}
                                <span class="file-name">{file.name}</span>
                            </a>
                        </div>
                        <span class="col">{formatDistanceToNow(file.lastModified)}</span>
                        <span class="col-1 text-end">{prettyBytes(file.size)}</span>
                        <span class="col text-end"><ExportButtons key={file.key} /></span>
                    </div>
                </span>
            {/each}
        </div>
        {#if selectedFile}
            <ResultsFilePreview file={selectedFile} />
        {/if}
    {/if}
</div>

<style>
    .file-icon {
        vertical-align: middle;
    }
    a:hover .file-name {
        text-decoration: underline;
        text-underline-offset: 0.2em;
    }
</style>
