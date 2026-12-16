<script lang="ts">
    import type { Snippet } from "svelte";
    import { builder } from "./store.svelte";

    interface Props {
        size?: "lg" | "xl";
        /** Fixed height (CSS length) regardless of content, so the header doesn't move as the body changes. */
        height?: string;
        /** Accessible name for a modal whose header has no heading; otherwise give the heading the id `header` receives. */
        label?: string;
        header: Snippet<[titleId: string]>;
        children: Snippet;
        /** Submit buttons in here close the modal; use type="button" for ones that shouldn't. */
        footer?: Snippet;
    }
    let { size = "lg", height, label, header, children, footer }: Props = $props();

    const titleId = $props.id();
    let dialog: HTMLDialogElement;

    // A native modal <dialog> gives us the backdrop, Esc to close, and focus going back where it was.
    const show = (el: HTMLDialogElement) => el.showModal();

    // No clickable ::backdrop (the dialog fills the viewport), so press and release around the content both count; a drag out doesn't.
    let pressedOutside = false;
    const isOutside = (e: PointerEvent) => e.button === 0 && e.target === e.currentTarget;
</script>

<!-- `.modal` supplies the --bs-modal-* variables that Bootstrap's modal parts are styled with. -->
<dialog
    class="modal"
    bind:this={dialog}
    {@attach show}
    aria-label={label}
    aria-labelledby={label ? undefined : titleId}
    onclose={() => (builder.modal = null)}
    onpointerdown={(e) => (pressedOutside = isOutside(e))}
    onpointerup={(e) => pressedOutside && isOutside(e) && dialog.close()}
>
    <div class="modal-dialog modal-dialog-centered modal-dialog-scrollable modal-{size}">
        <div class="modal-content" style:height>
            <div class="modal-header">
                {@render header(titleId)}
                <form method="dialog" class="ms-auto">
                    <button class="btn-close" aria-label="Close"></button>
                </form>
            </div>
            <div class="modal-body">
                {@render children()}
            </div>
            {#if footer}
                <form method="dialog" class="modal-footer">
                    {@render footer()}
                </form>
            {/if}
        </div>
    </div>
</dialog>

<style>
    /* Fill the viewport like Bootstrap's .modal, instead of the browser's centred dialog box. */
    dialog.modal[open] {
        display: block;
        width: 100%;
        height: 100%;
        max-width: none;
        max-height: none;
        margin: 0;
        padding: 0;
        border: 0;
        background: transparent;
    }
    /* Keep scrolling inside the modal from scrolling the page behind it. */
    dialog:modal {
        overscroll-behavior: contain;
    }
    dialog::backdrop {
        background-color: rgb(0 0 0 / 0.5);
        overflow: hidden;
        overscroll-behavior: contain;
    }
</style>
