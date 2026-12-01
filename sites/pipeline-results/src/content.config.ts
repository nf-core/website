// No collections of its own (ResultsBrowser.svelte lists the S3 bucket from the browser), but the shared
// PipelinePageLayout and navbar query these main-site collections.
import { advisories, blog, events } from "@utils/shared-collections";

export const collections = { advisories, blog, events };
