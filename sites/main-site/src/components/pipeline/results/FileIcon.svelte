<script lang="ts">
    import * as icons from "file-icons-js";
    import "file-icons-js/css/style.css";

    let { name }: { name: string } = $props();
    let iconClass = $derived(icons.getClass(name));
</script>

{#if iconClass}
    <span class={iconClass + " file-icon me-2"}></span>
{:else}
    <i class="fa-regular fa-file me-2"></i>
{/if}

<style>
    .file-icon {
        vertical-align: middle;
    }
</style>
