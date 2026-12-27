<script lang="ts">
    interface Props {
        text: string;
        /** Shown if the renderer can't be loaded, instead of the plain text. */
        fallback?: string;
    }
    let { text, fallback = text }: Props = $props();

    // The text can come from anyone, so it's sanitised: natively, or with DOMPurify where that's missing.
    async function render(el: HTMLElement) {
        const source = text;
        // Plain text until the libraries, which load on first use, are there.
        el.textContent = source;
        try {
            const { marked } = await import("marked");
            const html = await marked.parse(source);
            // The Sanitizer API isn't in this project's DOM types yet.
            const native = el as HTMLElement & { setHTML?: (html: string) => void };
            if (native.setHTML) native.setHTML(html);
            else el.innerHTML = (await import("dompurify")).default.sanitize(html);
        } catch (error) {
            console.error("Rendering Markdown failed:", error);
            el.textContent = fallback;
        }
    }
</script>

<div class="markdown" {@attach (el) => void render(el)}></div>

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
