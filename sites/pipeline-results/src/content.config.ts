// No collections of its own (ResultsBrowser.svelte lists the S3 bucket from the browser), but the shared
// PipelinePageLayout queries main-site's advisories.
import { advisories } from "@utils/shared-collections";

export const collections = { advisories };
