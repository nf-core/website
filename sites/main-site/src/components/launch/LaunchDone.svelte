<script lang="ts">
    import CopyButton from "@components/CopyButton.svelte";
    import { changedParams, nextflowCommand, seqeraFields, type Launch } from "./params";

    interface Props {
        launch: Launch;
        id: string;
        save: (changes: Partial<Launch>) => Promise<string | undefined>;
    }
    let { launch, id, save }: Props = $props();

    const COPY_LABEL =
        '<i class="fa-regular px-1 fa-clipboard" aria-hidden="true"></i><span class="visually-hidden">Copy</span>';
    const PARAMS_FILE = "nf-params.json";
    let params = $derived(changedParams(launch));
    let hasParams = $derived(Object.keys(params).length > 0);
    let seqera = $derived(seqeraFields(launch));
    let error = $state("");

    async function backToEditor() {
        error = (await save({ status: "waiting_for_user" })) ?? "";
    }
</script>

{#snippet code(text: string)}
    <div class="position-relative mb-3">
        <pre class="border rounded p-3 pe-5 mb-0"><code>{text}</code></pre>
        <div class="position-absolute top-0 end-0 m-2">
            <CopyButton
                {text}
                label={COPY_LABEL}
                classes="btn btn-sm btn-outline-secondary"
                copiedClasses="btn btn-sm btn-success"
            />
        </div>
    </div>
{/snippet}

<h2>Launch parameters saved</h2>
{#if launch.cli_launch}
    <p>
        The <code>nf-core pipelines launch</code> command running in your terminal should have automatically detected your
        settings. Follow the prompts in your command line to launch the pipeline.
    </p>
    <p>
        If the launch command has stopped running for any reason, you can still launch by following the instructions
        below:
    </p>
{:else}
    <p>Your workflow parameters are ready to go! Follow the instructions below to launch your pipeline:</p>
{/if}

<h3>If your system has an internet connection</h3>
<p>
    The easiest way to launch this workflow is by using the <code>nf-core/tools</code> helper package. Once installed (<a
        href="/docs/nf-core-tools"
        target="_blank"
    >
        see documentation
    </a>), simply run the following command and follow the prompts:
</p>
{@render code(`nf-core pipelines launch --id ${id}`)}

<h3>Launch using Seqera Platform</h3>
{#if seqera}
    <p>
        Clicking the button below will take you to the
        <a href="https://seqera.io/platform/" target="_blank">Seqera Platform</a> launch page with all parameters set, ready
        for launch (requires a Seqera Platform account).
    </p>
    <form method="get" action="https://cloud.seqera.io/quicklaunch" target="_blank" class="mb-3">
        {#each Object.entries(seqera) as [name, value] (name)}
            <input type="hidden" {name} {value} />
        {/each}
        <button type="submit" class="btn btn-primary btn-nf-tower">
            <span class="me-1" aria-hidden="true">🚀</span> Launch on Seqera Platform
        </button>
    </form>
{:else}
    <p>
        Sorry, this feature is only supported for nf-core pipelines{#if launch.pipeline}, not for <code>
                {launch.pipeline}
            </code>{/if}.
    </p>
{/if}

<h3>Launching with no internet and without nf-core/tools</h3>
{#if hasParams}
    <p>
        You can run this pipeline with just Nextflow installed by copying the JSON below to a file called
        <code>{PARAMS_FILE}</code>:
    </p>
    {@render code(JSON.stringify(params, null, 4))}
    <p>Then, launch Nextflow with the following command:</p>
{:else}
    <p>Launch Nextflow with the following command:</p>
{/if}
{@render code(nextflowCommand(launch, hasParams ? PARAMS_FILE : undefined))}

<h3>Continue editing</h3>
<p>If you would like to continue editing your workflow parameters, click the button below:</p>
<button type="button" class="btn btn-outline-primary" onclick={backToEditor}>
    <i class="fas fa-pencil-alt me-1" aria-hidden="true"></i> Return to editor
</button>
<div role="alert" class="text-danger mt-2">{error}</div>

<style lang="scss">
    @import "@styles/_variables.scss";

    .btn-nf-tower {
        background-color: $nf-tower-color;
        border-color: $nf-tower-color;

        &:active,
        &:focus,
        &:hover {
            background-color: shade-color($nf-tower-color, 5%);
            border-color: shade-color($nf-tower-color, 5%);
        }
    }
</style>
