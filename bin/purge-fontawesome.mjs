import { resolve } from "node:path";
import purgeCSSPlugin from "@fullhuman/postcss-purgecss";

const repoRoot = resolve(import.meta.dirname, "..");
const FONTAWESOME_CSS = /[\\/]styles[\\/]fontawesome[\\/]css[\\/]/;

/**
 * Build-only PurgeCSS for the Font Awesome CSS, keeping icons used in any sub-site's src or in bin/.
 * Other CSS is untouched: Bootstrap adds classes from JS. Icon classes must appear as literal strings,
 * so runtime-built names like `fa-${name}` would be purged.
 */
export default function purgeFontAwesome() {
    return {
        name: "purge-fontawesome",
        hooks: {
            "astro:config:setup": ({ command, updateConfig }) => {
                if (command !== "build") return;
                const purge = purgeCSSPlugin({
                    content: [
                        `${repoRoot}/sites/*/src/**/*.{astro,svelte,ts,js,mjs,md,mdx,html,json,yml,yaml}`,
                        `${repoRoot}/bin/**/*.{ts,js,mjs}`,
                    ],
                });
                updateConfig({
                    vite: {
                        css: {
                            postcss: {
                                plugins: [
                                    {
                                        postcssPlugin: "purge-fontawesome",
                                        OnceExit(root, helpers) {
                                            if (FONTAWESOME_CSS.test(root.source?.input.file ?? "")) {
                                                return purge.OnceExit(root, helpers);
                                            }
                                        },
                                    },
                                ],
                            },
                        },
                    },
                });
            },
        },
    };
}
