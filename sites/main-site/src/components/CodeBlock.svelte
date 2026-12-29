<!--
    Renders the same markup as Expressive Code with starlight-codeblocks, for code that is only known in the browser.
    The page has to contain hidden, prerendered code blocks in #code-block-assets (see launch.astro). They bring the
    styles, the script behind the copy button and, if `title` is set, the file icon. A block with the same code is used
    as is, so fixed code in there doesn't need the highlighter.
-->
<script lang="ts">
    import { highlightLines } from "@components/highlight";

    let { code, lang, title }: { code: string; lang: "bash" | "json" | "yaml"; title?: string } = $props();

    // Our own prerendered HTML, so it is safe to insert.
    let prerendered = $derived(
        Array.from(document.querySelectorAll<HTMLElement>("#code-block-assets [data-code]"))
            .find((button) => button.dataset.code === code)
            ?.closest("figure")?.outerHTML,
    );
    let titleHtml = $derived(
        Array.from(document.querySelectorAll("#code-block-assets .title")).find((el) => el.textContent === title)
            ?.innerHTML,
    );
    let plainLines = $derived(code.split("\n").map((content) => [{ content, htmlStyle: undefined }]));
</script>

<!-- No whitespace between the tags, since it would show up inside the <pre>. -->
<!-- prettier-ignore -->
{#snippet rows(lines: { content: string; htmlStyle?: Record<string, string> }[][])}{#each lines as line, i (i)}<div class="ec-line"><div class="code">{#each line as { content, htmlStyle }, j (j)}<span style:--0={htmlStyle?.["--0"]} style:--1={htmlStyle?.["--1"]}>{content}</span>{:else}<br />{/each}</div></div>{/each}{/snippet}

<div class="expressive-code">
    {#if prerendered}
        {@html prerendered}
    {:else}
        <figure class={["frame", title && "has-title"]}>
            <figcaption class="header">
                {#if title}<span class="title">
                        {#if titleHtml}{@html titleHtml}{:else}{title}{/if}
                    </span>{/if}
            </figcaption>
            <!-- prettier-ignore -->
            <pre data-language={lang}><code>{#await highlightLines(code, lang).catch(() => plainLines)}{@render rows(plainLines)}{:then lines}{@render rows(lines)}{/await}</code></pre>
            <div class="copy">
                <div aria-live="polite"></div>
                <button type="button" title="Copy to clipboard" data-copied="Copied!" data-code={code}>
                    <div></div>
                </button>
            </div>
        </figure>
    {/if}
</div>
