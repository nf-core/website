// Syntax highlighting for result file previews, in the browser. Loaded lazily (only when a preview
// opens) and limited to the grammars the previews need, with Shiki's pure-JS regex engine so no
// wasm is downloaded. Same themes as the site's Expressive Code blocks (bin/satteri/expressive-code-config.ts).
import type { HighlighterCore } from "shiki/core";

const THEMES = { light: "github-light-default", dark: "github-dark-default" } as const;

/** File extension -> Shiki language. Anything else is shown as plain text. */
const LANG_BY_EXTENSION: Record<string, string> = {
    json: "json",
    yaml: "yaml",
    yml: "yaml",
    nf: "nextflow",
    config: "nextflow",
    csv: "csv",
    tsv: "tsv",
    log: "log",
};

let highlighter: Promise<HighlighterCore> | undefined;

function getHighlighter(): Promise<HighlighterCore> {
    highlighter ??= (async () => {
        const [{ createHighlighterCore }, { createJavaScriptRegexEngine }] = await Promise.all([
            import("shiki/core"),
            import("shiki/engine/javascript"),
        ]);
        return createHighlighterCore({
            themes: [import("shiki/themes/github-light-default.mjs"), import("shiki/themes/github-dark-default.mjs")],
            langs: [
                import("shiki/langs/json.mjs"),
                import("shiki/langs/yaml.mjs"),
                import("shiki/langs/nextflow.mjs"),
                import("shiki/langs/csv.mjs"),
                import("shiki/langs/tsv.mjs"),
                import("shiki/langs/log.mjs"),
            ],
            engine: createJavaScriptRegexEngine(),
        });
    })();
    return highlighter;
}

/** Returns highlighted HTML (a <pre class="shiki">) using CSS variables for both themes. */
export async function highlight(code: string, extension: string): Promise<string> {
    const lang = LANG_BY_EXTENSION[extension] ?? "text";
    return (await getHighlighter()).codeToHtml(code, { lang, themes: THEMES, defaultColor: false });
}
