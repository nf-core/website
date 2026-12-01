import { defineCollection } from "astro:content";
import { z } from "astro/zod";
import { glob } from "astro/loaders";
import { metroMapLoader } from "@utils/loaders";
import { advisories, blog, events } from "@utils/shared-collections";
import pipelines_json from "@public/pipelines.json";

const about = defineCollection({
    loader: glob({ pattern: "**/[^_]*.{md,mdx}", base: "./src/content/about" }),
    schema: z.object({
        title: z.string(),
        description: z.string(),
        md_github_url: z.url().optional(),
        minHeadingDepth: z.number().optional(),
        maxHeadingDepth: z.number().optional(),
    }),
});

const specialInterestGroups = defineCollection({
    loader: glob({ pattern: "**/[^_]*.{md,mdx}", base: "./src/content/special-interest-groups" }),
    schema: z
        .object({
            title: z.string(),
            subtitle: z.string(),
            groupName: z.string(),
            // for index.md pages also require lead and pipelines
            leads: z
                .array(z.string())
                .or(z.array(z.record(z.string(), z.string())))
                .optional(),
            pipelines: z
                .array(z.string())
                .optional()
                .transform((data) => {
                    // sort the pipelines by name
                    return data?.sort();
                }),
        })
        .refine((data) => {
            if (data?.leads && !data.pipelines) {
                throw new Error("`pipelines` must be set if `leads` is");
            }
            return true;
        }),
});

const hackathonProjects = defineCollection({
    loader: glob({ pattern: "**/[^_]*.{md,mdx}", base: "./src/content/hackathon-projects" }),
    schema: z
        .object({
            title: z.string(),
            category: z.enum(["pipelines", "components", "tooling", "community", "special-interest-groups"]),
            location: z.string().optional(),
            leaders: z.record(
                z.string(),
                z.object({
                    name: z.string(),
                    slack: z
                        .string()
                        .url()
                        .refine(
                            (url) => !url || url.startsWith("https://nfcore.slack.com/"),
                            (url) => ({ message: "leaders `slack` must be a nf-core or Nextflow slack URL: " + url }),
                        )
                        .optional(),
                }),
            ),
            color: z
                .string()
                .refine((data) => {
                    if (data && !data.startsWith("#") && !data.startsWith("'#")) {
                        throw new Error('`color` must start with "#"');
                    }
                    return true;
                })
                .optional(),
            intro_video: z.string().optional(),
            image: z.string().optional(),
            image_alt: z.string().optional(),
            slack: z
                .string()
                .url()
                .refine((url) => {
                    if (!url.startsWith("https://nfcore.slack.com/")) {
                        throw new Error("`slack` must be a nf-core slack URL: " + url);
                    }
                    return true;
                }),
        })
        .refine((data) => {
            // Check if headerImage is present but headerImageAlt is not
            if (data.image && !data.image_alt) {
                throw new Error("Please provide alt text for your `image` in `image_alt`.");
            }
            // Return true if the validation should pass
            return true;
        }),
});

const metroMaps = defineCollection({
    loader: metroMapLoader(pipelines_json),
    schema: z.object({
        name: z.string(),
        url: z.url(),
        svg: z.string().optional(),
    }),
});

export const collections = {
    "metro-maps": metroMaps,
    events,
    about,
    blog,
    "special-interest-groups": specialInterestGroups,
    "hackathon-projects": hackathonProjects,
    advisories,
};
