<script lang="ts">
    import Modal from "./Modal.svelte";
    import { applyLayout, findParam, getLayout } from "./schema";
    import { builder } from "./store.svelte";

    let { id }: { id: string } = $props();

    let title = $derived(findParam(builder.schema, id)?.title ?? id);
    let params = $derived(getLayout(builder.schema).params);
    let search = $state("");
    let selected: string[] = $state([]);
    let lastClicked: string | null = null;

    let visible = $derived(params.filter((param) => param.includes(search.trim())));

    function toggle(e: MouseEvent, param: string) {
        const checked = (e.currentTarget as HTMLInputElement).checked;
        // Shift-click selects the range since the last clicked parameter.
        let range = [param];
        if (e.shiftKey && lastClicked) {
            const [a, b] = [visible.indexOf(lastClicked), visible.indexOf(param)].sort((x, y) => x - y);
            if (a !== -1) range = visible.slice(a, b + 1);
        }
        selected = checked ? [...new Set([...selected, ...range])] : selected.filter((s) => !range.includes(s));
        lastClicked = param;
    }

    function move() {
        const layout = getLayout(builder.schema);
        layout.groups.find((g) => g.id === id)!.params.push(...params.filter((p) => selected.includes(p)));
        layout.params = params.filter((p) => !selected.includes(p));
        applyLayout(builder.schema, layout);
    }
</script>

<Modal>
    {#snippet header(titleId)}
        <h1 class="modal-title h4" id={titleId}>Move parameters into "{title}"</h1>
    {/snippet}

    {#if params.length === 0}
        <div class="alert alert-info mb-0">No ungrouped parameters available.</div>
    {:else}
        <search class="input-group">
            <span class="input-group-text"><i class="fas fa-search" aria-hidden="true"></i></span>
            <!-- svelte-ignore a11y_autofocus -->
            <input
                type="search"
                class="form-control"
                placeholder="Search parameters"
                aria-label="Search parameters"
                bind:value={search}
                autofocus
            />
        </search>
        <p class="small text-body-secondary mb-0 mt-2">
            Select a range of parameters by holding the shift key while selecting two parameters.
        </p>
        <table class="table table-sm">
            <thead>
                <tr>
                    <th scope="col" style="width:1%"></th>
                    <th scope="col">Parameter</th>
                    <th scope="col">Description</th>
                </tr>
            </thead>
            <tbody>
                {#each visible as param (param)}
                    <tr>
                        <td>
                            <input
                                type="checkbox"
                                id="group-move-{param}"
                                aria-label="Move this parameter"
                                checked={selected.includes(param)}
                                onclick={(e) => toggle(e, param)}
                            />
                        </td>
                        <td><label for="group-move-{param}" class="font-monospace">{param}</label></td>
                        <td>
                            <label for="group-move-{param}" class="small">
                                {builder.schema.properties?.[param]?.description ?? ""}
                            </label>
                        </td>
                    </tr>
                {/each}
            </tbody>
        </table>
    {/if}

    {#snippet footer()}
        <div class="btn-group me-auto" role="group">
            <button
                type="button"
                class="btn btn-outline-secondary"
                onclick={() => (selected = [...new Set([...selected, ...visible])])}
            >
                Select all
            </button>
            <button
                type="button"
                class="btn btn-outline-secondary"
                onclick={() => (selected = selected.filter((s) => !visible.includes(s)))}
            >
                Deselect all
            </button>
        </div>
        <button class="btn btn-secondary">Cancel</button>
        <button class="btn btn-primary" disabled={selected.length === 0} onclick={move}>
            {selected.length === 0
                ? "Move parameters"
                : `Move ${selected.length} parameter${selected.length === 1 ? "" : "s"}`}
        </button>
    {/snippet}
</Modal>
