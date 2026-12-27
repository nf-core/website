<script lang="ts">
    import { tick, untrack } from "svelte";
    import Markdown from "@components/markdown/Markdown.svelte";
    import ParamField from "./ParamField.svelte";
    import {
        allFields,
        displayName,
        getGroups,
        initialValues,
        inputId,
        toAnswers,
        validateValue,
        type Field,
        type Launch,
    } from "./params";

    interface Props {
        launch: Launch;
        /** Empty until the launch is first saved. */
        id: string;
        save: (changes: Partial<Launch>) => Promise<string | undefined>;
    }
    let { launch, id, save }: Props = $props();

    // The launch only changes by saving, which leaves this form.
    const groups = untrack(() => getGroups(launch.schema));
    const fields = allFields(groups);
    let values = $state(untrack(() => initialValues(groups, launch)));
    let showHidden = $state(false);
    let saving = $state(false);
    let saveError = $state("");

    // Errors only show from the first submit on, and then update while typing.
    let submitted = $state(false);
    let errors = $derived(
        new Map(
            (submitted ? fields : [])
                .map((field) => [field.id, validateValue(field, values[field.id])] as const)
                .filter(([, message]) => message),
        ),
    );
    let errorCount = $derived(`${errors.size} parameter${errors.size === 1 ? "" : "s"} with errors`);
    const hasHidden = fields.some((field) => field.hidden);
    const isVisible = (field: Field) => showHidden || !field.hidden || errors.has(field.id);
    let visibleGroups = $derived(groups.filter((group) => group.fields.some(isVisible)));

    const focusField = (id: string) => document.getElementById(inputId(id))?.focus();

    async function onsubmit(e: SubmitEvent) {
        e.preventDefault();
        submitted = true;
        await tick();
        if (errors.size) return focusField([...errors.keys()][0]);
        saving = true;
        saveError = (await save({ ...toAnswers(groups, values, launch), status: "launch_params_complete" })) ?? "";
        saving = false;
    }

    let form: HTMLFormElement;
    let progress = $state(0);
    let currentGroup = $state(groups[0]?.id);

    function updateProgress() {
        const { top, height } = form.getBoundingClientRect();
        progress = Math.min(100, Math.max(0, (-top / Math.max(1, height - window.innerHeight)) * 100));
        const passed = [...form.querySelectorAll("fieldset")].filter((el) => el.getBoundingClientRect().top < 200);
        currentGroup = passed.at(-1)?.id ?? groups[0]?.id;
    }
    let currentTitle = $derived(groups.find((group) => group.id === currentGroup)?.title);
</script>

<svelte:window onscroll={updateProgress} />

{#snippet launchButton(label: string, classes = "")}
    <button
        type="submit"
        class="btn {errors.size ? 'btn-danger' : 'btn-primary'} {classes}"
        title="Save parameters and {launch.cli_launch ? 'return to the command line' : 'copy command to launch'}"
        disabled={saving}
    >
        <i class="fad fa-rocket-launch me-1" aria-hidden="true"></i>
        {label}
    </button>
{/snippet}

<div class="alert alert-info">
    {#if launch.pipeline && launch.pipeline !== "."}
        <p class="lead mb-0">
            Pipeline: <code>{launch.pipeline}</code>
            {#if launch.revision}(<code>{launch.revision}</code>){/if}
        </p>
    {/if}
    {#if id}
        <p class="lead mb-0">
            Launch ID: <code>{id}</code>
            {#if launch.expires}<small>(expires {new Date(launch.expires * 1000).toLocaleString()})</small>{/if}
        </p>
    {/if}
</div>
<p>
    Go through the pipeline inputs below, setting them to the values that you would like. When you're done, click
    <em>Launch</em> and your parameters will be saved.
    {#if launch.cli_launch}
        The <code>nf-core pipelines launch</code> command running in the background should detect your changes and give you
        further instructions.
    {/if}
</p>
{#if !launch.cli_launch}
    <p>
        You will then get a command that you can use to directly launch the workflow. For those running on a system with
        no internet connection, you can copy the parameters JSON to a file and use the supplied command to launch.
    </p>
{/if}

<div class="row flex-wrap-reverse flex-lg-wrap">
    <div class="col-12 col-lg-9">
        <form bind:this={form} id="launch-form" novalidate {onsubmit}>
            <div class="toolbar sticky-top-under d-flex align-items-center gap-3 border rounded shadow-sm px-3 py-2">
                <div class="flex-grow-1">
                    <span class={errors.size ? "text-danger" : "text-body-secondary"}>
                        {errors.size ? errorCount : currentTitle}
                    </span>
                    <div class="progress" aria-hidden="true">
                        <div class="progress-bar" class:bg-danger={errors.size} style:width="{progress}%"></div>
                    </div>
                </div>
                {@render launchButton("Launch")}
            </div>

            {#each visibleGroups as group (group.id)}
                <fieldset id={group.id} class="card mt-4">
                    <legend class="card-header h2 mt-0">
                        {#if group.icon}<i class="{group.icon} fa-fw me-2" aria-hidden="true"></i>{/if}
                        {group.title}
                    </legend>
                    <div class="card-body">
                        {#if group.description}<Markdown text={group.description} />{/if}
                        {#if group.help_text}
                            <div class="form-text"><Markdown text={group.help_text} /></div>
                        {/if}
                        {#each group.fields as field (field.id)}
                            {#if isVisible(field)}
                                <ParamField {field} bind:value={values[field.id]} error={errors.get(field.id)} />
                            {/if}
                        {/each}
                    </div>
                </fieldset>
            {/each}

            <div class="mt-5 text-center">
                {@render launchButton("Launch workflow", "btn-lg")}
                <div role="alert" class="small text-danger mt-2">
                    {#if errors.size}
                        Please fix validation errors before launching: {errorCount}.
                    {:else if saveError}
                        {saveError}
                    {/if}
                </div>
            </div>
        </form>
    </div>
    <div class="col-12 col-lg-3">
        <nav class="toc sticky-top-under border-start ps-3 pt-2" aria-label="Parameter groups">
            {#if errors.size}
                <div class="alert alert-danger p-2 small">
                    <p class="mb-1">There was a problem validating some of your parameters:</p>
                    <ul class="mb-0 ps-3">
                        {#each errors.keys() as id (id)}
                            <li>
                                <!-- Focuses the field, which also scrolls to it. -->
                                <button
                                    type="button"
                                    class="btn btn-link btn-sm p-0 text-start font-monospace"
                                    onclick={() => focusField(id)}
                                >
                                    {displayName(id)}
                                </button>
                            </li>
                        {/each}
                    </ul>
                </div>
            {/if}
            <strong class="d-block text-secondary border-bottom">On this page</strong>
            <ul class="list-unstyled small my-2">
                {#each visibleGroups as group (group.id)}
                    <li>
                        <a
                            class="d-block py-1 text-decoration-none"
                            class:text-body={group.id !== currentGroup}
                            class:fw-bold={group.id === currentGroup}
                            aria-current={group.id === currentGroup ? "location" : undefined}
                            href="#{group.id}"
                        >
                            {#if group.icon}<i class="{group.icon} fa-fw me-1" aria-hidden="true"></i>{/if}
                            {group.title}
                        </a>
                    </li>
                {/each}
            </ul>
            {#if hasHidden}
                <button
                    type="button"
                    class="btn btn-sm btn-outline-secondary w-100"
                    title="Parameters that do not typically need to be altered for a normal run are hidden by default"
                    aria-pressed={showHidden}
                    onclick={() => (showHidden = !showHidden)}
                >
                    <i class="fas {showHidden ? 'fa-eye' : 'fa-eye-slash'} me-1" aria-hidden="true"></i>
                    {showHidden ? "Hide" : "Show"} hidden params
                </button>
            {/if}
            <p class="small text-end mt-3 d-none d-lg-block">
                <a href="#launch-form" class="text-body-secondary">
                    <i class="fas fa-arrow-to-top" aria-hidden="true"></i> Back to top
                </a>
            </p>
        </nav>
    </div>
</div>

<style lang="scss">
    @import "@styles/_variables.scss";

    .toolbar {
        background-color: var(--bs-tertiary-bg);
        z-index: 10;
    }
    .progress {
        height: 2px;
    }
    .progress-bar {
        transition: none;
    }
    legend {
        padding-top: 0.75rem;
    }
    fieldset,
    form {
        scroll-margin-top: 9rem;
    }
    .toc {
        max-height: calc(100vh - 5rem);
        overflow-y: auto;
        @include media-breakpoint-down(lg) {
            position: static;
            max-height: none;
            margin-bottom: 1rem;
        }
    }
</style>
