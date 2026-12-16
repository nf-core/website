<script lang="ts">
    import { onMount, tick } from "svelte";
    import { slide } from "svelte/transition";
    import CopyButton from "@components/CopyButton.svelte";
    import HelpTextModal from "./HelpTextModal.svelte";
    import IconPicker from "./IconPicker.svelte";
    import LoadSchema from "./LoadSchema.svelte";
    import { highlightJson } from "./highlightJson.svelte";
    import MoveParamsModal from "./MoveParamsModal.svelte";
    import SchemaRow from "./SchemaRow.svelte";
    import SettingsModal from "./SettingsModal.svelte";
    import {
        addGroup,
        addParam,
        findParam,
        getLayout,
        moveItem,
        removeInvalidIcons,
        shiftItem,
        type Schema,
    } from "./schema";
    import { autosave, builder, finish, markSaved, openModal, serialise } from "./store.svelte";

    const BLANK_SCHEMA: Schema = {
        $schema: "https://json-schema.org/draft/2020-12/schema",
        $id: "https://raw.githubusercontent.com/YOUR_PIPELINE/main/nextflow_schema.json",
        title: "Nextflow pipeline parameters",
        description:
            "This pipeline uses Nextflow and processes some kind of data. The JSON Schema was built using the nf-core pipeline schema builder.",
        type: "object",
        properties: {},
    };

    const COPY_LABEL = '<i class="far fa-copy me-2"></i> Copy pipeline schema';
    const COPIED_LABEL = '<i class="fas fa-clipboard-check me-2"></i> Schema copied!';

    let loading = $state(true);
    let loadError = $state("");
    let sendStatus = $state("");
    let collapsed: Record<string, boolean> = $state({});
    // Shown on the page instead of alert(), which blocks it; each message once, as it's also the key.
    let notices: string[] = $state([]);
    function notify(message: string) {
        if (!notices.includes(message)) notices.push(message);
    }
    let root: HTMLElement | undefined = $state();

    let layout = $derived(getLayout(builder.schema));
    let json = $derived(serialise(builder.schema));
    let highlightedJson = $derived(highlightJson(json));
    // Rows are keyed by their param object, which survives renames, so a renamed row keeps its focus.
    const objectOf = (id: string) => findParam(builder.schema, id)!;

    onMount(async () => {
        const id = new URLSearchParams(location.search).get("id");
        if (!id) return (loading = false);
        const response = await fetch(`/pipeline_schema_builder?id=${encodeURIComponent(id)}&api=true`).catch(
            () => null,
        );
        const build = await response?.json().catch(() => null);
        loading = false;
        if (build?.status !== "waiting_for_user" && build?.status !== "web_builder_edited") {
            loadError = build?.message ?? "Could not load the schema.";
            return;
        }
        let schema = build.schema;
        if (!schema || typeof schema !== "object" || Array.isArray(schema)) {
            notify("Error: Could not load schema JSON! Substituted for a blank schema.");
            schema = structuredClone(BLANK_SCHEMA);
        }
        // Before cleaning, so the cleaned schema counts as a change and is autosaved.
        markSaved(build.schema);
        const removed = removeInvalidIcons(schema);
        if (removed.length) {
            notify(`FontAwesome icons did not match the regex /^fa[a-z -]+$/ and were removed: ${removed.join(", ")}`);
        }
        builder.schema = schema;
        builder.id = id;
        builder.expires = build.expires;
    });

    $effect(() => {
        if (builder.id) autosave(json);
    });

    async function focusRow(id: string, field = "id", select = false) {
        await tick();
        const row = root?.querySelector(`.schema-row[data-id="${CSS.escape(id)}"]`);
        const input = row?.querySelector<HTMLInputElement>(`[data-field="${field}"]`);
        input?.focus();
        if (select) {
            row?.scrollIntoView({ block: "center" });
            input?.select();
        }
    }

    async function finished() {
        sendStatus = "Saving schema..";
        window.scrollTo({ top: 0 });
        sendStatus = (await finish()) ? "Ok, that's it - done!" : "Oops, something went wrong!";
    }

    function backToEditor() {
        notify(
            "nf-core schema build will have now exited. Any further change will have to be manually copied to your schema file. Note that you can run nf-core schema build as often as you like for updates.",
        );
        builder.finished = false;
    }

    // Delayed, as the row's refocus after a move would otherwise be announced over it.
    let announcement = $state("");
    let announceTimer: ReturnType<typeof setTimeout> | undefined;
    function announce(message: string) {
        announcement = "";
        clearTimeout(announceTimer);
        announceTimer = setTimeout(() => (announcement = message), 500);
    }

    function positionOf(id: string) {
        const { groups, params } = layout;
        const groupIndex = groups.findIndex((g) => g.id === id);
        const name = (itemId: string) => findParam(builder.schema, itemId)?.title ?? itemId;
        if (groupIndex !== -1) return `group ${name(id)} to position ${groupIndex + 1} of ${groups.length}`;
        const group = groups.find((g) => g.params.includes(id));
        const list = group?.params ?? params;
        const place = group ? `in group ${name(group.id)}` : "among ungrouped parameters";
        return `${id} to position ${list.indexOf(id) + 1} of ${list.length} ${place}`;
    }

    /** Runs a move and announces where the item ended up, if it moved at all. */
    function moveAndAnnounce(id: string, move: () => void) {
        const before = positionOf(id);
        move();
        const after = positionOf(id);
        if (after !== before) announce(`Moved ${after}`);
    }

    // Keyboard shortcuts: (Shift+)Enter moves down (up) a row, Ctrl/Cmd+Shift+, opens settings, Ctrl/Cmd+Shift+↑/↓ (or ↑/↓ on the grip) moves the row.
    function onkeydown(e: KeyboardEvent) {
        const target = e.target as HTMLElement;
        const row = target.closest<HTMLElement>(".schema-row");
        const field = target.dataset.field;
        if (!row || !field) return;
        const id = row.dataset.id!;
        const withModifier = e.shiftKey && (e.ctrlKey || e.metaKey);
        const arrow = e.key === "ArrowUp" || e.key === "ArrowDown";
        const plainKey = !e.shiftKey && !e.ctrlKey && !e.metaKey && !e.altKey;
        if (e.key === "Enter" && target.matches("input, select")) {
            // This Enter confirms an IME composition (Chinese, Japanese, Korean, ...); 229 catches Safari.
            if (e.isComposing || e.keyCode === 229) return;
            e.preventDefault();
            const rows = [...root!.querySelectorAll<HTMLElement>(".schema-row")];
            const next = rows[rows.indexOf(row) + (e.shiftKey ? -1 : 1)];
            next?.querySelector<HTMLElement>(`[data-field="${field}"]`)?.focus();
        } else if (withModifier && (e.key === "," || e.key === "<")) {
            e.preventDefault();
            openModal("settings", id);
        } else if (arrow && (withModifier || (field === "grip" && plainKey))) {
            e.preventDefault();
            moveAndAnnounce(id, () => shiftItem(builder.schema, id, e.key === "ArrowUp" ? -1 : 1));
            focusRow(id, field);
        }
    }

    // Groups can only be dropped between groups; params anywhere else.
    let drag: { id: string; group: boolean } | null = $state(null);
    let drop: { group: string | null; index: number } | null = $state(null);

    function startDrag(e: DragEvent, id: string, group: boolean) {
        drag = { id, group };
        e.dataTransfer!.effectAllowed = "move";
        e.dataTransfer!.setData("text/plain", id);
        const item = (e.currentTarget as HTMLElement).closest(group ? ".schema-group" : ".schema-row");
        if (item) e.dataTransfer!.setDragImage(item, 20, 20);
    }

    const inLowerHalf = (e: DragEvent) => {
        const rect = (e.currentTarget as HTMLElement).getBoundingClientRect();
        return e.clientY > rect.top + rect.height / 2;
    };

    function setDrop(e: DragEvent, group: string | null, index: number) {
        e.preventDefault();
        e.stopPropagation();
        if (drop?.group !== group || drop.index !== index) drop = { group, index };
    }

    function overParam(e: DragEvent, group: string | null, index: number) {
        if (drag && !drag.group) setDrop(e, group, index + (inLowerHalf(e) ? 1 : 0));
    }

    function overGroup(e: DragEvent, id: string, index: number) {
        if (!drag) return;
        if (drag.group) setDrop(e, null, index + (inLowerHalf(e) ? 1 : 0));
        else setDrop(e, id, inLowerHalf(e) ? layout.groups[index].params.length : 0);
    }

    function overRoot(e: DragEvent) {
        if (drag) setDrop(e, null, drag.group ? layout.groups.length : layout.params.length);
    }

    function ondrop(e: DragEvent) {
        e.preventDefault();
        if (drag && drop) {
            const [item, target] = [drag, drop];
            moveAndAnnounce(item.id, () =>
                moveItem(builder.schema, item.id, item.group ? null : target.group, target.index),
            );
        }
        drag = drop = null;
    }

    const showDrop = (group: boolean, container: string | null, index: number) =>
        drag?.group === group && drop?.index === index && (group || drop.group === container);
</script>

{#snippet paramRows(ids: string[], group: string | null)}
    {#if ids.length === 0 && showDrop(false, group, 0)}<div class="drop-line"></div>{/if}
    {#each ids as id, i (objectOf(id))}
        <div
            class="drop-target param-target"
            class:drop-before={showDrop(false, group, i)}
            class:drop-after={i === ids.length - 1 && showDrop(false, group, ids.length)}
            ondragover={(e) => overParam(e, group, i)}
            role="presentation"
        >
            <SchemaRow {id} ondragstart={(e) => startDrag(e, id, false)} />
        </div>
    {/each}
{/snippet}

{#if loading}
    <div class="text-center my-5">
        <i class="text-success fa-regular fa-spinner-third fa-spin fa-3x" aria-label="Loading schema"></i>
    </div>
{:else if !builder.id}
    {#if loadError}
        <div class="alert alert-danger">{loadError}</div>
    {/if}
    <LoadSchema />
{:else}
    <p class="lead">
        Schema cache ID: <code>{builder.id}</code>
        <small>(expires {new Date(builder.expires * 1000).toLocaleString()})</small>
    </p>

    <div role="alert">
        {#each notices as notice (notice)}
            <div class="alert alert-warning alert-dismissible">
                {notice}
                <button
                    type="button"
                    class="btn-close"
                    aria-label="Dismiss"
                    onclick={() => (notices = notices.filter((n) => n !== notice))}
                ></button>
            </div>
        {/each}
    </div>

    <div class="toolbar sticky-top-under d-flex flex-wrap gap-2 align-items-center border rounded shadow-sm">
        <div class="btn-group" role="group">
            <button
                class="btn btn-sm btn-outline-secondary"
                disabled={builder.finished}
                onclick={() => focusRow(addParam(builder.schema), "id", true)}
            >
                <i class="fas fa-plus-square me-1"></i> Add parameter
            </button>
            <button
                class="btn btn-sm btn-outline-secondary"
                disabled={builder.finished}
                onclick={() => focusRow(addGroup(builder.schema), "id", true)}
            >
                <i class="fas fa-folder-plus me-1"></i> Add group
            </button>
        </div>
        <div class="btn-group" role="group">
            <button
                class="btn btn-sm btn-outline-secondary"
                disabled={builder.finished}
                onclick={() => layout.groups.forEach(({ id }) => (collapsed[id] = true))}
            >
                <i class="fas fa-folder me-1"></i> Collapse groups
            </button>
            <button
                class="btn btn-sm btn-outline-secondary"
                disabled={builder.finished}
                onclick={() => (collapsed = {})}
            >
                <i class="fas fa-folder-open me-1"></i> Expand groups
            </button>
        </div>
        <button
            class="btn btn-sm btn-outline-secondary"
            disabled={builder.finished}
            onclick={() => window.scrollTo({ top: 0, behavior: "smooth" })}
        >
            <i class="fas fa-arrow-to-top me-1"></i> Back to top
        </button>
        <button class="btn btn-sm btn-primary ms-auto" onclick={finished}>
            <i class="fas fa-check-square me-1"></i> Finished
        </button>
    </div>

    {#if builder.finished}
        <div class="card mb-5">
            <div class="card-body">
                <h2>{sendStatus}</h2>
                <p>
                    If you still have <code>nf-core pipelines schema build</code> running in the background, it should now
                    update with your new schema. You can close this window.
                </p>
                <p>
                    If you didn't use <code>nf-core pipelines schema build</code> or it has already exited, copy the
                    schema below and paste it in to your pipeline's <code>nextflow_schema.json</code> file.
                </p>
                <p>
                    Remember that you can run <code>nf-core pipelines schema build</code> as many times as you like to make
                    incremental updates.
                </p>
                <p class="text-center">
                    <CopyButton
                        text={json}
                        classes="btn btn-outline-secondary h-auto"
                        copiedClasses="btn btn-success h-auto"
                        label={COPY_LABEL}
                        copiedLabel={COPIED_LABEL}
                    />
                </p>
                <p class="text-center">
                    <button class="btn btn-outline-secondary" onclick={backToEditor}>
                        <i class="fas fa-brackets-curly me-2"></i> Back to editor
                    </button>
                </p>
            </div>
        </div>
    {:else}
        <!-- svelte-ignore a11y_no_noninteractive_element_interactions -->
        <div
            bind:this={root}
            {onkeydown}
            ondragover={overRoot}
            {ondrop}
            ondragend={() => (drag = drop = null)}
            role="list"
        >
            {#each layout.groups as group, i (objectOf(group.id))}
                <div
                    class="drop-target group-target"
                    class:drop-before={showDrop(true, null, i)}
                    class:drop-after={i === layout.groups.length - 1 && showDrop(true, null, layout.groups.length)}
                    ondragover={(e) => overGroup(e, group.id, i)}
                    role="presentation"
                >
                    <div class="card schema-group">
                        <div class="card-header p-0">
                            <SchemaRow
                                id={group.id}
                                group
                                collapsed={!!collapsed[group.id]}
                                ontogglecollapse={() => (collapsed[group.id] = !collapsed[group.id])}
                                ondragstart={(e) => startDrag(e, group.id, true)}
                            />
                        </div>
                        {#if !collapsed[group.id]}
                            <div class="card-body" transition:slide={{ duration: 150 }}>
                                {#if group.params.length === 0}
                                    <p class="drop-help">Drag and drop a parameter here</p>
                                {/if}
                                {@render paramRows(group.params, group.id)}
                            </div>
                        {/if}
                    </div>
                </div>
            {/each}
            {@render paramRows(layout.params, null)}
        </div>
    {/if}

    <h3>Pipeline JSON Schema</h3>
    <p>
        This is the schema for your pipeline. As you change values in the form above, it will update. When you are
        finished, click <em>Finished</em> in the top toolbar.
    </p>
    {#if highlightedJson}
        <div class="form-control font-monospace json-schema json-highlight">{@html highlightedJson}</div>
    {:else}
        <textarea class="form-control font-monospace json-schema" readonly rows="30" value={json}></textarea>
    {/if}

    <p class="visually-hidden" role="status">{announcement}</p>

    {#if builder.modal?.kind === "settings"}
        <SettingsModal id={builder.modal.id} />
    {:else if builder.modal?.kind === "help"}
        <HelpTextModal id={builder.modal.id} />
    {:else if builder.modal?.kind === "move"}
        <MoveParamsModal id={builder.modal.id} />
    {:else if builder.modal?.kind === "icon"}
        <IconPicker id={builder.modal.id} />
    {/if}
{/if}

<style lang="scss">
    .toolbar {
        margin: 1rem 0 0.8rem;
        padding: 0.5rem 1rem;
        background-color: var(--bs-tertiary-bg);
        z-index: 10;
    }
    .schema-group .card-body {
        padding: 1rem 1rem 0.5rem;
    }
    // Drop targets tile without gaps (spacing is padding, not margin), so the pointer is always over one.
    .drop-target {
        position: relative;
    }
    .param-target {
        padding-bottom: 0.5rem;
    }
    .group-target {
        padding: 0.5rem 0;
    }
    // Drawn over the gap rather than inserted, so showing it doesn't move the rows under the pointer.
    .drop-before::before,
    .drop-after::after {
        content: "";
        position: absolute;
        left: 0;
        right: 0;
        height: 0.25rem;
        border-radius: 0.125rem;
        background-color: var(--bs-success);
        pointer-events: none;
        z-index: 1;
    }
    .param-target.drop-before::before {
        top: -0.375rem;
    }
    .param-target.drop-after::after {
        bottom: 0.125rem;
    }
    .group-target.drop-before::before {
        top: -0.125rem;
    }
    .group-target.drop-after::after {
        bottom: -0.125rem;
    }
    .drop-help {
        font-size: 80%;
        font-style: italic;
        color: var(--bs-secondary-color);
        margin-bottom: 0.5rem;
    }
    .drop-line {
        height: 0.25rem;
        margin-bottom: 0.5rem;
        border-radius: 0.125rem;
        background-color: var(--bs-success);
    }
    .json-schema {
        font-size: 0.7rem;
    }
    div.json-schema {
        max-height: 30lh;
        overflow: auto;
    }
    /* Shared with LoadSchema's editor, which is only ever shown inside this component. */
    :global(.json-highlight pre.shiki) {
        margin: 0;
        font: inherit;
    }
</style>
