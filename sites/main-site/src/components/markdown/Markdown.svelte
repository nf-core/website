<script lang="ts">
    import { renderMarkdown } from "./renderMarkdown";

    interface Props {
        text: string;
        /** Shown if the renderer can't be loaded, instead of the plain text. */
        fallback?: string;
    }
    let { text, fallback = text }: Props = $props();

    // Plain text until the renderer has loaded.
    function render(el: HTMLElement) {
        el.textContent = text;
        renderMarkdown(el, text).catch((error) => {
            console.error("Rendering Markdown failed:", error);
            el.textContent = fallback;
        });
    }
</script>

<div class="markdown" {@attach render}></div>

<style>
    .markdown :global(> :last-child) {
        margin-bottom: 0;
    }
    .markdown :global(pre) {
        white-space: pre-wrap;
    }
    .markdown :global(:is(th, td)) {
        border: 1px solid var(--bs-border-color);
        padding: 0.25rem 0.5rem;
    }
</style>
