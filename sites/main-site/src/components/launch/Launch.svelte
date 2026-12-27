<script lang="ts">
    import LaunchDone from "./LaunchDone.svelte";
    import LaunchForm from "./LaunchForm.svelte";
    import PickPipeline from "./PickPipeline.svelte";
    import { loadLaunch, newLaunch, saveLaunch, type Pipelines } from "./api";
    import type { Launch } from "./params";

    let { pipelines }: { pipelines: Pipelines } = $props();

    // Rendered with client:only, so the URL is available right away.
    const query = new URLSearchParams(location.search);
    let id = $state(query.get("id") ?? "");
    let launch = $state.raw<Launch>();

    /** Loads the launch that the URL asks for, if any. */
    async function load() {
        const pipeline = query.get("pipeline");
        if (id) launch = await loadLaunch(id);
        else if (pipeline) launch = await newLaunch(pipelines, pipeline, query.get("release") ?? undefined);
    }
    const loading = load();

    /** Saves the changes and shows the page for the new status. Returns an error message if that failed. */
    async function save(changes: Partial<Launch>): Promise<string | undefined> {
        const updated = { ...launch!, ...changes };
        try {
            const savedId = await saveLaunch(updated, id);
            if (savedId !== id) history.replaceState(null, "", `?id=${savedId}`);
            id = savedId;
        } catch (e) {
            return `Saving failed: ${(e as Error).message}`;
        }
        launch = updated;
        window.scrollTo({ top: 0 });
    }
</script>

{#await loading}
    <div class="text-center my-5">
        <i class="text-success fa-regular fa-spinner-third fa-spin fa-3x" aria-label="Loading"></i>
    </div>
{:then}
    {#if !launch}
        <PickPipeline {pipelines} />
    {:else if launch.status === "launch_params_complete"}
        <LaunchDone {launch} {id} {save} />
    {:else}
        <LaunchForm {launch} {id} {save} />
    {/if}
{:catch error}
    <div class="alert alert-danger" role="alert">{error.message}</div>
    <PickPipeline {pipelines} />
{/await}
