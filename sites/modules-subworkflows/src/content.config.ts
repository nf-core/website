// No collections of its own (pages read public/components.json), but the shared navbar and banners
// query these main-site collections.
import { advisories, blog, events } from "@utils/shared-collections";

export const collections = { advisories, blog, events };
