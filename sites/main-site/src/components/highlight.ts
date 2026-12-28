// Loaded lazily, with only the needed grammars and Shiki's pure-JS regex engine (no wasm download).
import type { HighlighterCore, ThemedToken } from "shiki/core";
import { THEMES } from "@root/bin/satteri/expressive-code-config.ts";

const GRAMMARS = {
    bash: () => import("shiki/langs/bash.mjs"),
    json: () => import("shiki/langs/json.mjs"),
    yaml: () => import("shiki/langs/yaml.mjs"),
    nextflow: () => import("shiki/langs/nextflow.mjs"),
    csv: () => import("shiki/langs/csv.mjs"),
    tsv: () => import("shiki/langs/tsv.mjs"),
    log: () => import("shiki/langs/log.mjs"),
};
type Lang = keyof typeof GRAMMARS | "text";

const LANG_BY_EXTENSION: Record<string, Lang> = {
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

/** The shared highlighter, once it has the grammar for `lang`. */
async function getHighlighter(lang: Lang): Promise<HighlighterCore> {
    highlighter ??= (async () => {
        const [{ createHighlighterCore }, { createJavaScriptRegexEngine }] = await Promise.all([
            import("shiki/core"),
            import("shiki/engine/javascript"),
        ]);
        return createHighlighterCore({
            themes: [import("shiki/themes/github-light-default.mjs"), import("shiki/themes/github-dark-default.mjs")],
            engine: createJavaScriptRegexEngine(),
        });
    })();
    // "text" is built into Shiki.
    const [shiki, grammar] = await Promise.all([highlighter, lang === "text" ? undefined : GRAMMARS[lang]()]);
    if (grammar) await shiki.loadLanguage(grammar);
    return shiki;
}

/** Resolves to a synchronous highlighter for `lang`, for highlighting as the user types. */
export async function loadHighlight(lang: Lang): Promise<(code: string) => string> {
    const shiki = await getHighlighter(lang);
    return (code) => shiki.codeToHtml(code, { lang, themes: THEMES, defaultColor: false });
}

/** Splits code into lines of tokens, with their colours in the CSS variables that Expressive Code's stylesheet uses. */
export async function highlightLines(code: string, lang: Lang): Promise<ThemedToken[][]> {
    const { tokens } = (await getHighlighter(lang)).codeToTokens(code, {
        lang,
        themes: { 0: THEMES.dark, 1: THEMES.light },
        cssVariablePrefix: "--",
        defaultColor: false,
    });
    return tokens;
}

export async function highlight(code: string, extension: string): Promise<string> {
    return (await loadHighlight(LANG_BY_EXTENSION[extension] ?? "text"))(code);
}
