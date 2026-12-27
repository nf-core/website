<script lang="ts">
    import { slide } from "svelte/transition";
    import Markdown from "@components/markdown/Markdown.svelte";
    import { displayName, inputId, isBoolean, isNumeric, type Field } from "./params";

    interface Props {
        field: Field;
        value: string;
        /** Shown when set. */
        error?: string;
    }
    let { field, value = $bindable(), error }: Props = $props();

    let { id, param, required } = $derived(field);
    let domId = $derived(inputId(id));
    let helpOpen = $state(false);
    let describedBy = $derived(
        [param.description && `${domId}-description`, error && `${domId}-error`].filter(Boolean).join(" ") || undefined,
    );
</script>

{#snippet name()}
    {#if param.fa_icon}<i class="{param.fa_icon} fa-fw me-2" aria-hidden="true"></i>{/if}
    {displayName(id)}
    {#if required}<sup class="text-danger ms-1" title="Required">*</sup>{/if}
{/snippet}

<div class="param mt-3">
    <div class="input-group has-validation">
        {#if isBoolean(param)}
            <span class="input-group-text font-monospace" id="{domId}-label">{@render name()}</span>
            <div class="form-control" role="radiogroup" aria-labelledby="{domId}-label" aria-describedby={describedBy}>
                {#each ["true", "false"] as option (option)}
                    <div class="form-check form-check-inline mb-0">
                        <input
                            type="radio"
                            class="form-check-input"
                            id="{domId}-{option}"
                            name={domId}
                            value={option}
                            bind:group={value}
                        />
                        <label class="form-check-label" for="{domId}-{option}">
                            {option === "true" ? "True" : "False"}
                        </label>
                    </div>
                {/each}
            </div>
        {:else}
            <label class="input-group-text font-monospace" for={domId}>{@render name()}</label>
            {#if param.enum?.length}
                <select
                    class="form-select"
                    class:is-invalid={error}
                    id={domId}
                    {required}
                    aria-invalid={!!error}
                    aria-describedby={describedBy}
                    bind:value
                >
                    <option value="">[ Select an option ]</option>
                    {#each param.enum as option (option)}
                        <option value={String(option)}>{option}</option>
                    {/each}
                </select>
            {:else}
                <!-- Not type="number", which hides what was typed when it isn't one. -->
                <input
                    type="text"
                    inputmode={isNumeric(param) ? "decimal" : undefined}
                    class="form-control font-monospace"
                    class:is-invalid={error}
                    id={domId}
                    placeholder={param.default === undefined ? undefined : String(param.default)}
                    autocomplete="off"
                    spellcheck="false"
                    {required}
                    aria-invalid={!!error}
                    aria-describedby={describedBy}
                    bind:value
                />
            {/if}
        {/if}
        {#if param.help_text?.trim()}
            <button
                type="button"
                class="btn btn-outline-secondary"
                aria-expanded={helpOpen}
                aria-label="Help text for {displayName(id)}"
                title="Show help text"
                onclick={() => (helpOpen = !helpOpen)}
            >
                <i class="fas fa-question-circle" aria-hidden="true"></i>
            </button>
        {/if}
        {#if error}
            <div class="invalid-feedback d-block" id="{domId}-error">{error}</div>
        {/if}
    </div>
    {#if param.description}
        <div class="form-text" id="{domId}-description"><Markdown text={param.description} /></div>
    {/if}
    {#if helpOpen && param.help_text}
        <div class="card card-body small text-body-secondary mt-1 px-3 py-2" transition:slide={{ duration: 150 }}>
            <Markdown text={param.help_text} />
        </div>
    {/if}
</div>

<style>
    .param :is(input, select) {
        /* Clear of the navbar and the form's own sticky header when focused from the error list. */
        scroll-margin-top: 10rem;
    }
    .input-group-text {
        max-width: 100%;
        white-space: normal;
        overflow-wrap: anywhere;
    }
    .form-control[role="radiogroup"] {
        min-width: 11rem;
    }
</style>
