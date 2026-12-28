<script lang="ts">
    import CodeBlock from "@components/CodeBlock.svelte";
    import type { Pipelines } from "./api";

    let { pipelines }: { pipelines: Pipelines } = $props();
    let pipeline = $state("");
</script>

<p class="lead">
    This tool shows the available parameters for a pipeline in a form for you to fill in. It typically works in
    combination with the <a href="/docs/nf-core-tools"><code>nf-core</code> helper package</a>.
</p>

<h2>Launch a pipeline from the web</h2>
<p>
    Pick a pipeline and release below to show the launch form for that pipeline. When you click <em>Launch</em>, your
    inputs will be saved and you'll be shown the commands to use to launch the pipeline with your choices.
</p>
<!-- A plain GET form, so each pipeline's launch form has its own URL. -->
<form method="get" class="card card-body mb-3 d-flex flex-column flex-lg-row gap-3">
    <select class="form-select" name="pipeline" aria-label="Pipeline" required bind:value={pipeline}>
        <option value="">Select a pipeline</option>
        {#each Object.keys(pipelines).filter((name) => !pipelines[name].archived) as name (name)}
            <option>{name}</option>
        {/each}
    </select>
    <!-- Keyed, so that switching pipelines selects the latest release again. -->
    {#key pipeline}
        <select class="form-select" name="release" aria-label="Pipeline release" disabled={!pipeline}>
            {#each pipelines[pipeline]?.releases ?? ["Pipeline release"] as release (release)}
                <option>{release}</option>
            {/each}
        </select>
    {/key}
    <button type="submit" class="btn btn-primary text-nowrap" disabled={!pipeline}>
        <i class="fad fa-rocket me-1" aria-hidden="true"></i> Launch
    </button>
</form>
<p>
    For more options, such as launching a custom pipeline or using a GitHub branch, please use this tool locally - see
    below. Read more about the different nf-core pipelines on the <a href="/pipelines">Pipelines</a> page.
</p>

<h2>Launch a pipeline locally</h2>
<p>
    You can run <code>nf-core pipelines launch</code> to submit any pipeline schema to this page and set the parameters
    required for launch. This should work with any Nextflow pipeline (though the experience is best for pipelines that
    have a <code>nextflow_schema.json</code> file).
</p>
<p>For example, to launch the <a href="/atacseq">nf-core/atacseq</a> pipeline in your current directory:</p>
<CodeBlock code="nf-core pipelines launch atacseq" lang="bash" />
<p>To launch your own custom pipeline that you have locally:</p>
<CodeBlock code="nf-core pipelines launch ./my_pipeline/" lang="bash" />
<p>
    The tool will check the pipeline's schema and create one if none exists, and then ask if you want to use this web
    tool or the command-line wizard. See the
    <a href="/docs/nf-core-tools/cli/pipelines/launch">nf-core/tools docs</a> for an example.
</p>
<p>
    If you select <code>Web based</code>, then this web page will load with the pipeline parameters for you to fill in.
    The command-line tool will wait for you to click <em>Launch</em> and then offer to run Nextflow with the supplied parameters.
</p>
<p>
    The command-line wizard uses the exact same procedure, but runs entirely locally with a prompt system. That is best
    for those running on offline systems, or if you are concerned about sending sensitive information over the web.
</p>
<p>The nf-core website stores a cached copy of your answers for 2 weeks under a random ID.</p>
