<script>
    // The build time isn't in the page (that would change every page on every build, see buildTimeHeader()
    // in astro.config.base.mjs) but in this page's Server-Timing response header: `build;desc="<ISO time>"`.
    import { formatDistanceToNow } from "date-fns";
    import { onMount } from "svelte";

    let timestamp = $state(null);

    onMount(() => {
        // Not there in `astro dev` (no _headers) or browsers without serverTiming: the footer stays empty.
        const description = performance
            .getEntriesByType("navigation")[0]
            ?.serverTiming?.find((entry) => entry.name === "build")?.description;
        if (description && !isNaN(Date.parse(description))) timestamp = description;
    });
</script>

{#if timestamp}
    <span class="text-muted" title={timestamp}>
        Built {formatDistanceToNow(new Date(timestamp), { addSuffix: true })}
    </span>
{/if}
