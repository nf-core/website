// Collections queried by shared components on other sub-sites (see AGENTS.md). The glob `base` is a URL,
// so it resolves from any sub-site.
import { defineCollection } from "astro:content";
import { z } from "astro/zod";
import { glob } from "astro/loaders";
import semver from "semver";
import { markdown } from "@mashehu/astropub-md";

const contentDir = (name: string) => new URL(`../src/content/${name}`, import.meta.url);

const commonSchemas = {
    // semver lenient allows for 1.0 instead of enforcing 1.0.0
    semver_lenient: z.string().refine((val) => semver.valid(semver.coerce(val)), {
        message: "Must follow semantic versioning (e.g., 1.0, 1.0.0, 2.1.3-beta.1)",
    }),
    dateFormat: z.string().refine((s) => /^(\d{4}-\d{2}-\d{2})$/.test(s), {
        message: "Date must be in the format YYYY-MM-DD",
    }),
    timeWithOffset: z.string().refine((s) => /^(\d{2}:\d{2})([+-]\d{2}:\d{2})$/.test(s), {
        message: "Time must be in the format HH:MM+|-HH:MM where the +/-HH:MM is the UTC offset",
    }),
    container: z.enum([
        "Apptainer",
        "Charliecloud",
        "Docker",
        "Podman",
        "Sarus",
        "Shifter",
        "Singularity",
        "Conda",
        "Spack",
        "Wave",
    ]),
};

export const events = defineCollection({
    loader: glob({ pattern: "**/[^_]*.{md,mdx}", base: contentDir("events") }),
    schema: z
        .object({
            title: z.string(),
            subtitle: z.string(),
            shortTitle: z.string().optional(),
            type: z.enum(["bytesize", "talk", "hackathon", "training"]),
            startDate: commonSchemas.dateFormat,
            startTime: commonSchemas.timeWithOffset,
            endDate: commonSchemas.dateFormat,
            endTime: commonSchemas.timeWithOffset,
            announcement: z
                .object({
                    text: z.string().optional(),
                    start: z.date().optional(),
                    end: z.date().optional(),
                })
                .optional(),
            locations: z
                .array(
                    z.object({
                        name: z.string().optional(),
                        links: z.url().or(z.string().startsWith("#")).or(z.array(z.url())).optional(),
                        geoCoordinates: z.tuple([z.number(), z.number()]).optional(),
                        address: z.string().optional(),
                        country: z.string().optional(),
                        city: z.string().optional(),
                    }),
                )
                .optional(),
            links: z.array(z.url()).optional(),
            start: z.date().optional(),
            end: z.date().optional(),
            duration: z.string().optional(),
            embedAt: z.string().optional(),
            importTypeform: z.boolean().optional(),
            hackathonProjectListModals: z.string().optional(),
            youtubeEmbed: z.array(z.url()).optional().or(z.url()).optional(),
            hideExportButton: z.boolean().optional(),
            headerImage: z.url().or(z.string().startsWith("/assets/images/events/")).optional(),
            headerImageAlt: z.string().optional(),
        })
        .refine((data) => !data.headerImage || data.headerImageAlt, {
            message: "Please provide alt text for your `headerImage` in `headerImageAlt`.",
        })
        .transform(async (data) => {
            try {
                data.start = data.start ?? new Date(data.startDate + "T" + data.startTime);
                data.end = data.end ?? new Date(data.endDate + "T" + data.endTime);
            } catch {
                throw new Error("startDate and startTime must be in the format YYYY-MM-DD and HH:MM+|-HH:MM");
            }
            if (data.start.getTime() > data.end.getTime()) {
                throw new Error(`startDate ${data.start} must be before endDate ${data.end}`);
            }
            if (data.announcement?.start && data.announcement.end) {
                if (data.announcement.start.getTime() > data.announcement.end.getTime()) {
                    throw new Error("announcement.start must be before announcement.end");
                }
            }
            if (data.announcement?.text && !data.announcement.start && !data.announcement.end) {
                throw new Error("announcement.start and announcement.end must be set if announcement.text is");
            }
            if (data.locations?.[0]?.city && !data.locations?.[0]?.country) {
                throw new Error("locations.country must be set if locations.city is");
            }
            return {
                ...data,
                start: data.start!,
                end: data.end!,
                // Subtitle rendered to HTML for listings that support inline markdown. Kept separate
                // so `subtitle` stays plain text for everything else (e.g. the newsletter).
                renderedSubtitle: String(await markdown(data.subtitle)),
            };
        }),
});

export const advisories = defineCollection({
    loader: glob({ pattern: "**/[^_]*.{md,mdx}", base: contentDir("advisories") }),
    schema: z
        .object({
            title: z.string(),
            subtitle: z.string(),
            category: z
                .union([
                    z.enum(["pipelines", "modules", "subworkflows", "configuration"]),
                    z.array(z.enum(["pipelines", "modules", "subworkflows", "configuration"])),
                ])
                .transform((val) => (Array.isArray(val) ? val : [val])),
            type: z
                .union([
                    z.enum([
                        "known_regression",
                        "incompatibility",
                        "security",
                        "performance",
                        "data_corruption",
                        "scientific_advice",
                        "other",
                    ]),
                    z.array(
                        z.enum([
                            "known_regression",
                            "incompatibility",
                            "security",
                            "performance",
                            "data_corruption",
                            "scientific_advice",
                            "other",
                        ]),
                    ),
                ])
                .transform((val) => (Array.isArray(val) ? val : [val])),
            severity: z.enum(["low", "medium", "high", "critical"]),
            publishedDate: commonSchemas.dateFormat.transform((date) => new Date(date)),
            reporter: z.nullable(z.array(z.string()).or(z.array(z.record(z.string(), z.string())))),
            reviewer: z
                .array(z.string())
                .or(z.array(z.record(z.string(), z.string())))
                .optional(),
            pipelines: z
                .nullable(
                    z.union([
                        z.array(z.string()),
                        z.array(
                            z.object({
                                name: z.string(),
                                versions: z.array(commonSchemas.semver_lenient),
                            }),
                        ),
                    ]),
                )
                .transform((data) => {
                    if (!data) return data;

                    if (data.every((item) => typeof item === "string")) {
                        return (data as string[]).sort();
                    }

                    return (data as Array<{ name: string; versions: string[] }>).sort((a, b) =>
                        a.name.localeCompare(b.name),
                    );
                }),
            modules: z.nullable(z.array(z.string())).transform((data) => {
                if (!data) return data;
                return data?.sort();
            }),
            subworkflows: z.nullable(z.array(z.string())).transform((data) => {
                if (!data) return data;
                return data?.sort();
            }),
            configuration: z.nullable(z.array(z.string())).transform((data) => {
                if (!data) return data;
                return data?.sort();
            }),
            nextflowVersions: z.nullable(
                z.array(
                    z.string().refine(
                        (val) => {
                            let v = val
                                .split(".")
                                .map((v) => (/^\d+$/.test(v) ? parseInt(v) : v)) // remove leading zeros for spring releases
                                .join(".");
                            return semver.valid(semver.coerce(v));
                        },
                        {
                            error: "Must follow semantic versioning (e.g., 1.0, 1.0.0, 2.1.3-beta.1)",
                        },
                    ),
                ),
            ),
            nextflowExecutors: z.nullable(
                z.array(
                    z.enum([
                        "AWS Batch",
                        "Azure Batch",
                        "Bridge",
                        "Flux Executor",
                        "Google Cloud Batch",
                        "Google Life Sciences",
                        "HTCondor",
                        "HyperQueue",
                        "Kubernetes",
                        "Local",
                        "LSF",
                        "Moab",
                        "NQSII",
                        "OAR",
                        "PBS/Torque",
                        "PBS Pro",
                        "SGE",
                        "SLURM",
                    ]),
                ),
            ),
            softwareDependencies: z.nullable(
                z.union([
                    z.array(commonSchemas.container),
                    z.array(
                        z.object({
                            name: commonSchemas.container,
                            versions: z.array(commonSchemas.semver_lenient),
                        }),
                    ),
                ]),
            ),
            references: z.nullable(
                z.array(
                    z.object({
                        title: z.string(),
                        description: z.string(),
                        url: z.url(),
                    }),
                ),
            ),
        })
        .refine((data) => {
            if (data.severity === "critical" && !data.type.includes("security")) {
                throw new Error(
                    "Only security advisories can have critical severity. Other types can be high at maximum.",
                );
            }
            if (data.category.includes("pipelines") && !data.pipelines) {
                throw new Error("`pipelines` must be set if `category` is `pipelines`.");
            }
            if (data.category.includes("modules") && !data.modules) {
                throw new Error("Affected `modules` must be named set if `category` is `modules`.");
            }
            if (data.category.includes("subworkflows") && !data.subworkflows) {
                throw new Error("Affected `subworkflows` must be named set if `category` is `subworkflows`.");
            }
            return true;
        })
        // Subtitle rendered to HTML for listings; `subtitle` stays plain text (see events above).
        .transform(async (data) => ({ ...data, renderedSubtitle: String(await markdown(data.subtitle)) })),
});

export const blog = defineCollection({
    loader: glob({ pattern: "**/[^_]*.{md,mdx}", base: contentDir("blog") }),
    schema: z
        .object({
            title: z.string(),
            subtitle: z.string(),
            shortTitle: z.string().optional(),
            headerImage: z.url().or(z.string().startsWith("/assets/images/blog/")),
            headerImageAlt: z.string(),
            headerImageDim: z.tuple([z.number(), z.number()]).optional(),
            label: z.array(z.string()),
            pubDate: z.date(),
            authors: z.array(z.string()),
            draft: z.boolean().optional(),
            embedHeaderImage: z.boolean().optional(),
            announcement: z
                .object({
                    text: z.string().optional(),
                    start: z.date().optional(),
                    end: z.date().optional(),
                })
                .optional(),
            maxHeadingDepth: z.number().optional(),
        })
        .refine((data) => {
            if (data.headerImageDim && (!data.headerImage || !data.headerImage.startsWith("/assets/"))) {
                throw new Error(
                    "Please provide a `headerImage` that starts with `/assets/` if you are providing `headerImageDim`.",
                );
            }
            if (data.announcement?.start && data.announcement.end) {
                if (data.announcement.start.getTime() > data.announcement.end.getTime()) {
                    throw new Error("`announcement.start` must be before `announcement.end`");
                }
            }
            if (data.announcement?.text && !data.announcement.start && !data.announcement.end) {
                throw new Error("`announcement.start` and `announcement.end` must be set if `announcement.text` is");
            }
            return true;
        }),
});
