import { loadHighlight } from "@components/pipeline/results/highlight";

const MAX_LENGTH = 200_000;
let highlight = $state.raw<(code: string, lang: string) => string>();

// Browser only: the page is prerendered, and on failure the text just stays plain.
if (typeof window !== "undefined") loadHighlight().then((fn) => (highlight = fn), () => {});

/** Highlighted HTML for `json`, or undefined to show it as plain text (also while Shiki loads). */
export function highlightJson(json: string): string | undefined {
    // Re-highlighted on every edit, so very large schemas stay plain to keep typing responsive.
    if (!highlight || json.length > MAX_LENGTH) return undefined;
    return highlight(json, "json");
}
