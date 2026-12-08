<script lang="ts">
    import { NarrowTables } from "@components/store";

    // CSS selector of the table(s) to put in narrow mode (they get the `narrow` class)
    let { target }: { target: string } = $props();

    $effect(() => {
        document.querySelectorAll(target).forEach((el) => el.classList.toggle("narrow", $NarrowTables));
    });
</script>

<input type="checkbox" class="btn-check" id="narrow-mode" autocomplete="off" bind:checked={$NarrowTables} />
<label
    class="btn btn-sm btn-outline-success"
    for="narrow-mode"
    title="Hide the column names and shrink the cells, to fit more of the table on screen (hover a cell for details)"
    data-bs-toggle="tooltip"
>
    <i class="fa-solid fa-down-left-and-up-right-to-center me-1"></i>
    Narrow mode
</label>
