<script lang="ts">
    import {
        findParam,
        isGroupHidden,
        isRequired,
        PARAM_TYPES,
        renameItem,
        setHidden,
        setParamValue,
        setRequired,
    } from "./schema";
    import { builder, openModal } from "./store.svelte";
    import { reportError } from "./validity";

    interface Props {
        id: string;
        group?: boolean;
        collapsed?: boolean;
        ontogglecollapse?: () => void;
        ondragstart: (e: DragEvent) => void;
    }
    let { id, group = false, collapsed = false, ontogglecollapse, ondragstart }: Props = $props();

    let param = $derived(findParam(builder.schema, id)!);
    let types = $derived(PARAM_TYPES.includes(String(param.type)) ? PARAM_TYPES : [...PARAM_TYPES, String(param.type)]);

    // A rejected value is put back, then the reason shown on the field once any Tab has moved focus on.
    function update(e: Event, apply: (value: string) => string | undefined, previous: unknown) {
        const input = e.currentTarget as HTMLInputElement;
        const error = apply(input.value);
        if (!error) return;
        input.value = String(previous ?? "");
        setTimeout(() => {
            input.focus();
            reportError(input, error);
        });
    }
    // The whole row drags, but only when grabbed outside its inputs and buttons, so those still work normally.
    let draggable = $state(false);
    const arm = (e: PointerEvent) =>
        (draggable = !(e.target as HTMLElement).closest("input, select, textarea, button"));

    const setValue = (e: Event, key: string) =>
        update(e, (value) => setParamValue(builder.schema, id, key, value), param[key]);
</script>

<div
    class="row schema-row g-0"
    class:group-row={group}
    data-id={id}
    {draggable}
    {ondragstart}
    onpointerdown={arm}
    onpointerup={() => (draggable = false)}
    ondragend={() => (draggable = false)}
    role="listitem"
>
    <!-- Not a <button>: Firefox won't start a drag from one. -->
    <span
        class="col-auto align-self-stretch row-button grabber border-end"
        data-field="grip"
        role="button"
        tabindex="0"
        title="Drag, or press the up and down arrow keys, to reorder"
        aria-label="Move {group ? 'group' : 'parameter'} {id}"
        aria-keyshortcuts="ArrowUp ArrowDown"
    >
        <i class="fas fa-grip-vertical" aria-hidden="true"></i>
    </span>
    <button
        type="button"
        class="col-auto row-button"
        data-field="icon"
        aria-label="Choose icon"
        onclick={() => openModal("icon", id)}
    >
        <i class={param.fa_icon ? `${param.fa_icon} fa-fw` : "fas fa-icons fa-fw text-body-tertiary"}></i>
    </button>
    <div class="col">
        <label>
            {group ? "Title" : "ID"}
            <input
                type="text"
                class="font-monospace"
                data-field="id"
                value={group ? (param.title ?? id) : id}
                onchange={(e) =>
                    update(e, (value) => renameItem(builder.schema, id, value), group ? (param.title ?? id) : id)}
            />
        </label>
    </div>
    <div class="d-sm-none w-100"></div>
    <div class="col">
        <label>
            Description
            <input
                type="text"
                data-field="description"
                value={param.description ?? ""}
                onchange={(e) => setValue(e, "description")}
            />
        </label>
    </div>
    <button
        type="button"
        class="col-auto row-button"
        data-field="help"
        title="Add help text"
        aria-label="Edit help text"
        onclick={() => openModal("help", id)}
    >
        <i class="fas fa-book" class:text-body-tertiary={!param.help_text?.trim()}></i>
    </button>
    {#if group}
        <div class="col-auto d-none d-lg-block">
            <label>Type <input type="text" disabled value="Group" /></label>
        </div>
    {:else}
        <div class="col-auto">
            <label>
                Type
                <select data-field="type" value={param.type} onchange={(e) => setValue(e, "type")}>
                    {#each types as type}
                        <option value={type}>{type}</option>
                    {/each}
                </select>
            </label>
        </div>
        <div class="d-sm-none w-100"></div>
        <div class="col">
            <label>
                Default
                {#if param.type === "boolean"}
                    <select
                        data-field="default"
                        value={param.default ? "True" : "False"}
                        onchange={(e) => setValue(e, "default")}
                    >
                        <option>True</option>
                        <option>False</option>
                    </select>
                {:else if ["string", "integer", "number"].includes(String(param.type))}
                    <input
                        type={param.type === "string" ? "text" : "number"}
                        data-field="default"
                        min={param.minimum}
                        max={param.maximum}
                        value={param.default ?? ""}
                        onchange={(e) => setValue(e, "default")}
                    />
                {/if}
            </label>
        </div>
        <div class="col-auto">
            <label class="text-center">
                R<span class="d-none d-lg-inline">equired</span>
                <input
                    type="checkbox"
                    data-field="required"
                    checked={isRequired(builder.schema, id)}
                    onchange={(e) => setRequired(builder.schema, id, e.currentTarget.checked)}
                />
            </label>
        </div>
    {/if}
    <div class="col-auto">
        <label class="text-center">
            H<span class="d-none d-lg-inline">ide</span>
            <input
                type="checkbox"
                data-field="hidden"
                checked={group ? isGroupHidden(param) : !!param.hidden}
                onchange={(e) => setHidden(builder.schema, id, e.currentTarget.checked)}
            />
        </label>
    </div>
    <button
        type="button"
        class="col-auto row-button border-start"
        data-field="settings"
        title="Open settings"
        aria-label="Open settings"
        onclick={() => openModal("settings", id)}
    >
        <i class="fas fa-cog"></i>
    </button>
    {#if group}
        <button
            type="button"
            class="col-auto row-button"
            title="Select parameter(s) to be moved into this group"
            aria-label="Move parameters into this group"
            onclick={() => openModal("move", id)}
        >
            <i class="fas fa-folder-download"></i>
        </button>
        <button
            type="button"
            class="col-auto row-button"
            title={collapsed ? "Expand group" : "Collapse group"}
            aria-label={collapsed ? "Expand group" : "Collapse group"}
            aria-expanded={!collapsed}
            onclick={ontogglecollapse}
        >
            <i class="fas {collapsed ? 'fa-angle-double-left' : 'fa-angle-double-down'}"></i>
        </button>
    {/if}
</div>

<style lang="scss">
    .schema-row {
        font-size: 0.8rem;
        background-color: var(--bs-tertiary-bg);
        border: var(--bs-border-width) solid var(--bs-border-color);
        border-radius: var(--bs-border-radius);
        // In a group card's header, which has its own border.
        &.group-row {
            border: 0;
            border-radius: 0;
            background-color: transparent;
        }
        &:focus-within,
        & > div:hover,
        & > div:focus-within {
            background-color: var(--bs-secondary-bg);
        }
        & > div {
            padding: 0 0.5rem;
        }
    }
    label {
        color: var(--bs-secondary-color);
        margin: 0.2rem 0 0;
        font-size: 0.7rem;
        width: 100%;
    }
    input:not([type="checkbox"]),
    select {
        border: none;
        width: 100%;
        background-color: transparent;
        color: var(--bs-body-color);
        font-size: 0.8rem;
        margin-bottom: 0.4rem;
        &:focus-visible {
            outline: 2px solid var(--bs-primary);
            outline-offset: 1px;
            border-radius: var(--bs-border-radius-sm);
        }
        // A shape as well as a colour, so it doesn't rely on colour alone.
        &:user-invalid {
            text-decoration: wavy underline var(--bs-danger);
        }
    }
    select {
        appearance: none;
    }
    input[type="checkbox"] {
        display: block;
        margin: 0.4rem auto 0.6rem;
    }
    .row-button {
        line-height: 3rem;
        padding: 0 0.75rem;
        font-size: 1rem;
        border: 0;
        background-color: transparent;
        color: var(--bs-secondary-color);
        &:hover,
        &:focus-visible {
            background-color: var(--bs-secondary-bg);
            color: var(--bs-emphasis-color);
        }
    }
    .grabber {
        cursor: grab;
    }
</style>
