<script lang="ts">
    import { reportError } from "./validity";

    const EXAMPLE = {
        $schema: "https://json-schema.org/draft/2020-12/schema",
        $id: "https://raw.githubusercontent.com/YOUR_PIPELINE/main/nextflow_schema.json",
        title: "Nextflow pipeline parameters",
        description:
            "This pipeline uses Nextflow and processes some kind of data. The JSON Schema was built using the nf-core pipeline schema builder.",
        type: "object",
        properties: { some_parameter: { type: "string" } },
    };

    // Reports a parse error on the textarea itself, which clears once it is edited.
    function checkJson(e: SubmitEvent) {
        const textarea = (e.target as HTMLFormElement).elements.namedItem("schema") as HTMLTextAreaElement;
        try {
            JSON.parse(textarea.value);
        } catch (error) {
            e.preventDefault();
            reportError(textarea, `Schema JSON could not be parsed: ${error}`);
        }
    }
</script>

<h3>Load Schema</h3>
<p>
    If you previously ran <code>nf-core pipelines schema build</code> and forgot to save, you can resume editing by entering
    the build ID below:
</p>
<form method="get" class="d-flex gap-2 mb-2" style="max-width: 40rem;">
    <input type="text" class="form-control" name="id" placeholder="Build ID" aria-label="Build ID" required />
    <button type="submit" class="btn btn-primary">Load</button>
</form>
<p>
    Note that if you did save and want to continue editing, just run <code>nf-core pipelines schema build</code> in your workflow
    again.
</p>

<h3>New Schema</h3>
<p>
    Typically this page is launched automatically and prefilled by the <code>nf-core pipelines schema build</code>
    command (see the <a href="/docs/nf-core-tools">nf-core/tools docs</a> for more information), however you can also paste
    in a JSON Schema below.
</p>
<form method="post" action="/pipeline_schema_builder" onsubmit={checkJson}>
    <input type="hidden" name="post_content" value="json_schema" />
    <input type="hidden" name="version" value="web_input" />
    <label for="schema-input" class="form-label">Paste your JSON Schema:</label>
    <textarea
        name="schema"
        id="schema-input"
        class="form-control font-monospace small"
        rows="12"
        value={JSON.stringify(EXAMPLE, null, 4)}></textarea>
    <button type="submit" class="btn btn-primary my-3">Submit</button>
</form>
