<script lang="ts">
    import type { Snippet } from "svelte";
    import { builder } from "./store.svelte";

    interface Props {
        size?: "lg" | "xl";
        /** Fixed height (CSS length) regardless of content, so the header doesn't move as the body changes. */
        height?: string;
        /** Accessible name for a modal whose header has no heading; otherwise give the heading the id `header` receives. */
        label?: string;
        /** Whether closing would discard edits, so a close request asks first. */
        dirty?: boolean;
        header: Snippet<[titleId: string]>;
        children: Snippet;
        /** Submit buttons in here close the modal; use type="button" with `requestClose` for ones that should ask first. */
        footer?: Snippet<[requestClose: () => void]>;
    }
    let { size = "lg", height, label, dirty = false, header, children, footer }: Props = $props();

    const titleId = $props.id();
    let dialog: HTMLDialogElement;
    let confirmDialog: HTMLDialogElement;

    // A native modal <dialog> gives us the backdrop, Esc to close, and focus going back where it was.
    const show = (el: HTMLDialogElement) => el.showModal();

    // With unsaved edits, ask before closing; Discard then closes without asking again.
    function requestClose() {
        if (!dirty) dialog.close();
        else if (!confirmDialog.open) confirmDialog.showModal();
    }

    // Esc and the back gesture take the same path as the close buttons.
    function oncancel(e: Event) {
        if (!dirty) return;
        e.preventDefault();
        requestClose();
    }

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
    {oncancel}
    onclose={() => (builder.modal = null)}
    onpointerdown={(e) => (pressedOutside = isOutside(e))}
    onpointerup={(e) => pressedOutside && isOutside(e) && requestClose()}
>
    <div class="modal-dialog modal-dialog-centered modal-dialog-scrollable modal-{size}">
        <div class="modal-content" style:height>
            <div class="modal-header">
                {@render header(titleId)}
                <button type="button" class="btn-close ms-auto" aria-label="Close" onclick={requestClose}></button>
            </div>
            <div class="modal-body">
                {@render children()}
            </div>
            {#if footer}
                <form method="dialog" class="modal-footer">
                    {@render footer(requestClose)}
                </form>
            {/if}
        </div>
    </div>

    <!-- Outside .modal-dialog, whose `pointer-events: none` would otherwise be inherited. -->
    <dialog class="confirm-discard" bind:this={confirmDialog} aria-labelledby="{titleId}-discard">
        <h1 id="{titleId}-discard" class="h5">Discard unsaved changes?</h1>
        <form method="dialog" class="d-flex justify-content-end gap-2 mt-3">
            <!-- svelte-ignore a11y_autofocus -->
            <button class="btn btn-secondary" autofocus>Keep editing</button>
            <button type="button" class="btn btn-danger" onclick={() => dialog.close()}>Discard</button>
        </form>
    </dialog>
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
    .confirm-discard {
        max-width: 25rem;
        padding: 1.5rem;
        border: var(--bs-border-width) solid var(--bs-border-color);
        border-radius: var(--bs-border-radius-lg);
        background-color: var(--bs-body-bg);
        color: var(--bs-body-color);
    }
</style>
