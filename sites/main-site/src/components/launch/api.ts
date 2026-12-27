import { fetchBuild, postBuild } from "@components/buildApi";
import { removeInvalidIcons } from "@components/schema-builder/schema";
import { withNextflowFlags, type Launch } from "./params";

/** By name, with the releases that have a schema, latest first. Archived ones only launch from a link. */
export type Pipelines = Record<string, { releases: string[]; archived: boolean }>;

const API = "/launch";

/** Loads a saved launch, or throws an error with a message for the user. */
export async function loadLaunch(id: string): Promise<Launch> {
    const launch: Launch = await fetchBuild(API, id, ["waiting_for_user", "launch_params_complete"]);
    // The schema can come from anyone.
    removeInvalidIcons(launch.schema);
    return launch;
}

/** Starts a launch for an nf-core pipeline. It is only saved, and given an ID, once the form is submitted. */
export async function newLaunch(pipelines: Pipelines, name: string, release?: string): Promise<Launch> {
    if (!Object.hasOwn(pipelines, name)) throw new Error(`Pipeline ${name} not recognised, or it has no schema.`);
    const { releases } = pipelines[name];
    const revision = release || releases[0];
    const useCli = `Please launch using the command line tool instead: nf-core pipelines launch ${name} -r ${revision}`;
    if (!releases.includes(revision)) {
        throw new Error(`Could not find a pipeline schema for ${name} ${revision}. ${useCli}`);
    }
    const url = `https://raw.githubusercontent.com/nf-core/${name}/${revision}/nextflow_schema.json`;
    const response = await fetch(url).catch(() => null);
    const schema = response?.ok ? await response.json().catch(() => null) : null;
    if (!schema) throw new Error(`Could not load the pipeline schema for ${name} ${revision}. ${useCli}`);
    removeInvalidIcons(schema);
    return {
        status: "waiting_for_user",
        schema: withNextflowFlags(schema),
        nxf_flags: {},
        input_params: {},
        cli_launch: false,
        nextflow_cmd: `nextflow run nf-core/${name} -r ${revision}`,
        pipeline: `nf-core/${name}`,
        revision,
    };
}

/** Saves the launch, creating it if it has no ID yet. Returns its ID, or throws an error with a message for the user. */
export async function saveLaunch(launch: Launch, id: string): Promise<string> {
    const answers = {
        version: "web_launcher",
        status: launch.status,
        nxf_flags: JSON.stringify(launch.nxf_flags),
        input_params: JSON.stringify(launch.input_params),
    };
    const webUrl = await postBuild(
        API,
        id
            ? { ...answers, post_content: "json_schema_launcher_webform", cache_id: id }
            : {
                  ...answers,
                  post_content: "json_schema_launcher",
                  cli_launch: "false",
                  schema: JSON.stringify(launch.schema),
                  nextflow_cmd: launch.nextflow_cmd ?? "",
                  pipeline: launch.pipeline ?? "",
                  revision: launch.revision ?? "",
              },
    );
    return new URL(webUrl).searchParams.get("id")!;
}
