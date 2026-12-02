<script lang="ts">
    import { onMount } from "svelte";
    import { getNavbarStatus, isActive } from "@components/navbar/navbarStatus";

    interface Props {
        type: "event" | "blog";
        children?: import("svelte").Snippet;
    }

    let { type, children }: Props = $props();

    // Hidden until /navbar-status.json says a post or event is current, so nothing flashes on a quiet day.
    let show = $state(false);
    onMount(async () => {
        show = isActive((await getNavbarStatus())[type]);
    });
</script>

<div class={`event-indicator align-center d-inline-block ${type}`} class:d-none={!show}>
    {@render children?.()}
</div>

<style lang="scss">
    .event-indicator :global(svg[data-icon]) {
        width: 10pt;
        margin-bottom: 0.1rem;
    }
    .event-indicator :global(svg[data-icon] .fa-secondary) {
        opacity: 0.4;
    }
    .event-indicator.event {
        color: var(--bs-danger);
    }
    .event-indicator.blog {
        color: var(--bs-primary);
    }
</style>
