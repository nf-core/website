<script lang="ts">
    import Modal from "./Modal.svelte";
    import { findParam } from "./schema";
    import { builder } from "./store.svelte";

    let { id }: { id: string } = $props();

    let param = $derived(findParam(builder.schema, id)!);
    let search = $state("");
    let query = $derived(search.trim().toLowerCase());

    // Font Awesome class -> search terms. Loaded on demand: it's ~90 kB.
    const icons = import("./fa-icons.json").then((m) => Object.entries(m.default as Record<string, string>));

    const matches = ([className, terms]: [string, string]) =>
        !query || className.includes(query) || terms.includes(query);
</script>

<Modal height="40rem" label="Choose icon">
    {#snippet header()}
        <search class="flex-grow-1">
            <!-- svelte-ignore a11y_autofocus -->
            <input
                type="search"
                class="form-control"
                placeholder="Search icons"
                aria-label="Search icons"
                bind:value={search}
                autofocus
            />
        </search>
    {/snippet}

    {#await icons}
        <div class="text-center">
            <i class="fa-regular fa-spinner-third fa-spin fa-2x" aria-label="Loading icons"></i>
        </div>
    {:then icons}
        <form method="dialog" class="d-flex flex-wrap">
            {#each icons.filter(matches) as [className] (className)}
                <button
                    class="btn btn-sm m-1 {param.fa_icon === className
                        ? 'btn-success'
                        : 'btn-outline-secondary border-0'}"
                    title={className}
                    aria-label={className}
                    onclick={() => (param.fa_icon = className)}
                >
                    <i class="{className} fa-2x fa-fw"></i>
                </button>
            {/each}
        </form>
    {/await}
</Modal>
