<script lang="ts">
    import CopyButton from "@components/CopyButton.svelte";
    import { BUCKET, BUCKET_URL } from "./s3";

    let { key }: { key: string } = $props();
    let href = $derived(`${BUCKET_URL}/${key}`);
</script>

<div class="btn-group" role="group">
    <a class="btn btn-outline-secondary download-file-btn" {href} target="_blank" rel="noopener">Download file</a>
    <span class="btn btn-outline-secondary">
        <CopyButton
            text={href}
            label="Copy file URL"
            copiedLabel="Copied file URL <i class='fa-regular px-1 fa-clipboard-check'></i>"
        />
    </span>
    <span class="btn btn-outline-secondary">
        <CopyButton
            text={`s3://${BUCKET}/${key}`}
            label="Copy S3 URL"
            copiedLabel="Copied S3 URL <i class='fa-regular px-1 fa-clipboard-check'></i>"
        />
    </span>
</div>
