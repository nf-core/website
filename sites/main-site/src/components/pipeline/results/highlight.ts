// Loaded lazily, with only the needed grammars and Shiki's pure-JS regex engine (no wasm download).
import type { HighlighterCore } from "shiki/core";
import { THEMES } from "@root/bin/satteri/./expressive-code-config.ts";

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

/** Resolves to a synchronous highlighter, for highlighting as the user types. */
export async function loadHighlight(): Promise<(code: string, lang: string) => string> {
    const highlighter = await getHighlighter();
    return (code, lang) => highlighter.codeToHtml(code, { lang, themes: THEMES, defaultColor: false });
}

export async function highlight(code: string, extension: string): Promise<string> {
    return (await loadHighlight())(code, LANG_BY_EXTENSION[extension] ?? "text");
}
