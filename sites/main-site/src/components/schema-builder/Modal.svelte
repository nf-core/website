<script lang="ts">
    import type { Snippet } from "svelte";
    import { builder } from "./store.svelte";

    interface Props {
        size?: "lg" | "xl";
        /** Fixed height (CSS length) regardless of content, so the header doesn't move as the body changes. */
        height?: string;
        header: Snippet;
        children: Snippet;
        /** Submit buttons in here close the modal; use type="button" for ones that shouldn't. */
        footer?: Snippet;
    }
    let { size = "lg", height, header, children, footer }: Props = $props();

    // A native modal <dialog> gives us the backdrop, Esc to close, and focus going back where it was.
    const show = (dialog: HTMLDialogElement) => dialog.showModal();
</script>

<!-- `.modal` supplies the --bs-modal-* variables that Bootstrap's modal parts are styled with. -->
<dialog
    class="modal"
    {@attach show}
    onclose={() => (builder.modal = null)}
    onclick={(e) => e.target === e.currentTarget && e.currentTarget.close()}
>
    <div class="modal-dialog modal-dialog-centered modal-dialog-scrollable modal-{size}">
        <div class="modal-content" style:height>
            <div class="modal-header">
                {@render header()}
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
    dialog::backdrop {
        background-color: rgb(0 0 0 / 0.5);
    }
</style>
