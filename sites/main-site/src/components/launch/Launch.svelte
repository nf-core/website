<script lang="ts">
    import { onMount } from "svelte";
    import LaunchDone from "./LaunchDone.svelte";
    import LaunchForm from "./LaunchForm.svelte";
    import PickPipeline from "./PickPipeline.svelte";
    import { loadLaunch, newLaunch, saveLaunch, type Pipelines } from "./api";
    import type { Launch } from "./params";

    let { pipelines }: { pipelines: Pipelines } = $props();

    let loading = $state(true);
    let error = $state("");
    let id = $state("");
    let launch = $state.raw<Launch>();

    onMount(async () => {
        const query = new URLSearchParams(location.search);
        const queryId = query.get("id");
        const pipeline = query.get("pipeline");
        try {
            if (queryId) launch = await loadLaunch(queryId);
            else if (pipeline) launch = await newLaunch(pipelines, pipeline, query.get("release") ?? undefined);
            id = queryId ?? "";
        } catch (e) {
            error = (e as Error).message;
        }
        loading = false;
    });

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

{#if loading}
    <div class="text-center my-5">
        <i class="text-success fa-regular fa-spinner-third fa-spin fa-3x" aria-label="Loading"></i>
    </div>
{:else if !launch}
    {#if error}
        <div class="alert alert-danger" role="alert">{error}</div>
    {/if}
    <PickPipeline {pipelines} />
{:else if launch.status === "launch_params_complete"}
    <LaunchDone {launch} {id} {save} />
{:else}
    <LaunchForm {launch} {id} {save} />
{/if}
