/**
 * Renders Markdown into `el` in the browser. The text can come from anyone, so it's sanitised: natively,
 * or with DOMPurify where that's missing. Both libraries load on first use; rejects if they can't.
 */
export async function renderMarkdown(el: HTMLElement, text: string) {
    const { marked } = await import("marked");
    const html = await marked.parse(text);
    // The Sanitizer API isn't in this project's DOM types yet.
    const native = el as HTMLElement & { setHTML?: (html: string) => void };
    if (native.setHTML) native.setHTML(html);
    else el.innerHTML = (await import("dompurify")).default.sanitize(html);
}
