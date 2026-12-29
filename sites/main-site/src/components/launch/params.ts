// Turns a nextflow_schema.json into a form, and the answers into Nextflow flags and a params file.
// While editing, every value is a string. nf-core/tools converts those back itself, except for arrays and objects.
import { defsKey, type Param, type Schema } from "../schema-builder/schema.ts";
import { isSafeFlagValue, shellQuote } from "./shell.ts";

export interface Launch {
    status: "waiting_for_user" | "launch_params_complete";
    schema: Schema;
    nxf_flags: Record<string, unknown>;
    input_params: Record<string, unknown>;
    cli_launch: boolean;
    nextflow_cmd: string | null;
    pipeline: string | null;
    revision: string | null;
    /** Unix time; missing until the launch is first saved. */
    expires?: number;
}

export interface Field {
    id: string;
    param: Param;
    required: boolean;
    hidden: boolean;
}

export interface Group {
    /** Also the HTML id of its section. */
    id: string;
    title: string;
    icon: string;
    description?: string;
    help_text?: string;
    fields: Field[];
}

export type Values = Record<string, string>;

/** Nextflow's own options, shown as the first group. nf-core/tools adds the same group to its schemas. */
const NXF_FLAGS: Record<string, Param> = {
    "-name": {
        type: "string",
        description: "Unique name for this nextflow run",
        pattern: "^[a-zA-Z0-9_-]+$",
    },
    "-profile": { type: "string", description: "Configuration profile" },
    "-work-dir": { type: "string", description: "Work directory for intermediate files", default: "./work" },
    "-resume": {
        type: "boolean",
        description: "Resume previous run, if found",
        help_text:
            "Execute the script using the cached results, useful to continue executions that was stopped by an error",
        default: false,
    },
};

const isTrue = (text: string) => text.toLowerCase() === "true";
const isFlag = (id: string) => id.startsWith("-");
export const isBoolean = (param: Param) => param.type === "boolean";
export const isNumeric = (param: Param) => param.type === "number" || param.type === "integer";
export const displayName = (id: string) => (isFlag(id) ? id : `--${id}`);
export const inputId = (id: string) => `param-${id}`;

/** A copy of a pipeline's schema with the Nextflow options as its first group. */
export function withNextflowFlags(schema: Schema): Schema {
    const key = defsKey(schema);
    return {
        ...schema,
        [key]: {
            coreNextflow: {
                title: "Nextflow command-line flags",
                type: "object",
                description: "General Nextflow flags to control how the pipeline runs.",
                help_text:
                    "These are not specific to the pipeline and will not be saved in any parameter file. They are just used when building the `nextflow run` launch command.",
                properties: NXF_FLAGS,
            },
            ...schema[key],
        },
        allOf: [{ $ref: `#/${key}/coreNextflow` }, ...(schema.allOf ?? [])],
    };
}

function toGroup(id: string, title: string, icon: string, source: Param): Group {
    const fields = Object.entries(source.properties ?? {}).map(([paramId, param]) => ({
        id: paramId,
        param,
        required: !!source.required?.includes(paramId),
        hidden: isTrue(String(param.hidden)),
    }));
    return {
        id,
        title,
        icon,
        description: source.description,
        help_text: source.help_text,
        fields,
    };
}

/** The form's sections: the groups in `allOf` order, then ungrouped params. Empty ones are left out. */
export function getGroups(schema: Schema): Group[] {
    const key = defsKey(schema);
    const prefix = `#/${key}/`;
    const ids = (schema.allOf ?? []).flatMap(({ $ref }) => ($ref?.startsWith(prefix) ? $ref.slice(prefix.length) : []));
    const groups = [...new Set(ids)]
        .filter((id) => Object.hasOwn(schema[key] ?? {}, id))
        .map((id) => {
            const group = schema[key]![id];
            return toGroup(`group-${id.replace(/\W+/g, "_")}`, group.title ?? id, group.fa_icon ?? "", group);
        });
    const { properties, required } = schema;
    groups.push(toGroup("ungrouped-parameters", "Ungrouped parameters", "fas fa-list", { properties, required }));
    return groups.filter((group) => group.fields.length > 0);
}

export const allFields = (groups: Group[]) => groups.flatMap((group) => group.fields);

function toText(value: unknown): string {
    if (value === undefined || value === null) return "";
    return typeof value === "object" ? JSON.stringify(value) : String(value);
}

/** A param's value as the form holds it. An unset boolean is false in Nextflow; some schemas write `True`. */
function fieldText(param: Param, value: unknown): string {
    const text = toText(value);
    return isBoolean(param) ? String(isTrue(text)) : text;
}
const defaultText = (param: Param) => fieldText(param, param.default);

const typesOf = (param: Param) => [param.type ?? "string"].flat() as string[];
const structuredTypes = (param: Param) => typesOf(param).filter((type) => type === "array" || type === "object");

/** The array or object that `value` is the JSON of, if the param can be one. */
function parseStructured(param: Param, value: string): object | undefined {
    const types = structuredTypes(param);
    if (!types.length) return;
    try {
        const parsed = JSON.parse(value);
        if (parsed && typeof parsed === "object" && types.includes(Array.isArray(parsed) ? "array" : "object")) {
            return parsed;
        }
    } catch {
        // Not JSON.
    }
}

/** What the form starts with: saved answers, or else the schema's defaults. */
export function initialValues(
    groups: Group[],
    { nxf_flags, input_params }: Pick<Launch, "nxf_flags" | "input_params">,
) {
    const values: Values = {};
    for (const { id, param } of allFields(groups)) {
        const saved = (isFlag(id) ? nxf_flags : input_params)?.[id];
        values[id] = fieldText(param, saved ?? param.default);
    }
    return values;
}

/** Splits the form's values into the two objects that are saved, keeping saved answers that the form doesn't show. */
export function toAnswers(
    groups: Group[],
    values: Values,
    { nxf_flags, input_params }: Pick<Launch, "nxf_flags" | "input_params">,
) {
    const answers = { nxf_flags: { ...nxf_flags }, input_params: { ...input_params } };
    for (const { id, param } of allFields(groups)) {
        answers[isFlag(id) ? "nxf_flags" : "input_params"][id] = parseStructured(param, values[id]) ?? values[id];
    }
    return answers;
}

/** Whether `value` matches the pattern anywhere, as in JSON Schema. Patterns JavaScript can't read are left to the pipeline. */
function matches(pattern: string, value: string): boolean {
    try {
        return new RegExp(pattern).test(value);
    } catch {
        return true;
    }
}

/** Returns an error message if `value` doesn't fit the param. */
export function validateValue({ id, param, required }: Field, value: string): string | undefined {
    if (value.trim() === "") return required ? "This parameter is required" : undefined;
    if (isNumeric(param)) {
        const number = Number(value);
        if (param.type === "integer" && !/^\s*[+-]?\d+\s*$/.test(value)) return "Must be an integer";
        if (!Number.isFinite(number)) return "Must be a number";
        if (typeof param.minimum === "number" && number < param.minimum) return `Must be at least ${param.minimum}`;
        if (typeof param.maximum === "number" && number > param.maximum) return `Must be at most ${param.maximum}`;
    }
    if (param.enum?.length && !param.enum.map(String).includes(value)) {
        return `Must be one of: ${param.enum.join(", ")}`;
    }
    const structured = structuredTypes(param);
    const isText = typesOf(param).includes("string");
    // Some schemas have a default that isn't JSON; untouched, it isn't written to the params file.
    if (structured.length && !isText && !parseStructured(param, value) && value !== defaultText(param)) {
        return `Must be a JSON ${structured.join(" or ")}`;
    }
    if (isFlag(id) && !isSafeFlagValue(value)) return "Must not contain backslashes, backticks or shell commands";
    // As in JSON Schema, patterns only apply to strings.
    if (param.pattern && typeof toTyped(param, value) === "string" && !matches(param.pattern, value))
        return `Must match pattern ${param.pattern}`;
}

/** The value with the type its param has in the schema. */
function toTyped(param: Param, value: string): string | number | boolean | object {
    const types = typesOf(param);
    if (types.includes("boolean") && /^(true|false)$/i.test(value)) return isTrue(value);
    if ((types.includes("number") || types.includes("integer")) && value.trim() !== "") {
        const number = Number(value);
        if (Number.isFinite(number)) return number;
    }
    return parseStructured(param, value) ?? value;
}

/** The answers that differ from the schema's defaults, for `-params-file`. */
export function changedParams({ schema, input_params }: Launch): Record<string, unknown> {
    const fields = new Map(allFields(getGroups(schema)).map(({ id, param }) => [id, param]));
    const changed: [string, unknown][] = [];
    for (const [id, saved] of Object.entries(input_params)) {
        const param = fields.get(id);
        if (!param) {
            changed.push([id, saved]);
            continue;
        }
        const value = toTyped(param, toText(saved));
        if (JSON.stringify(value) === JSON.stringify(toTyped(param, defaultText(param)))) continue;
        // These can't be empty, so clearing one means using the default.
        if (value === "" && !typesOf(param).includes("string")) continue;
        changed.push([id, value]);
    }
    return Object.fromEntries(changed);
}

// Words that YAML 1.1, which Nextflow's parser follows, doesn't read as text.
const YAML_WORDS = /^(y|n|yes|no|on|off|true|false|null)$/i;

/** JSON is also valid YAML, apart from numbers like `1e-7`: YAML 1.1 only reads those as numbers with a decimal point. */
function yamlValue(value: unknown): string {
    if (typeof value === "number") return String(value).replace(/^(-?\d+)e/, "$1.0e");
    if (Array.isArray(value)) return `[${value.map(yamlValue).join(", ")}]`;
    if (value && typeof value === "object") {
        return `{${Object.entries(value)
            .map(([key, entry]) => `${JSON.stringify(key)}: ${yamlValue(entry)}`)
            .join(", ")}}`;
    }
    return JSON.stringify(value);
}

/** Params as a YAML params file, with one param per line. */
export function paramsToYaml(params: Record<string, unknown>): string {
    return Object.entries(params)
        .map(([id, value]) => {
            const key = /^[a-z_]\w*$/i.test(id) && !YAML_WORDS.test(id) ? id : JSON.stringify(id);
            return `${key}: ${yamlValue(value)}`;
        })
        .join("\n");
}

/** The Nextflow flags that are set to something other than their default. */
function changedFlags({ nxf_flags }: Launch): Record<string, string> {
    const flags = Object.entries(NXF_FLAGS).map(([id, param]) => [id, fieldText(param, nxf_flags[id]).trim()]);
    return Object.fromEntries(flags.filter(([id, value]) => value !== "" && value !== defaultText(NXF_FLAGS[id])));
}

/** The complete `nextflow run` command for the answers. */
export function nextflowCommand(launch: Launch, paramsFile?: string): string {
    const args = Object.entries(changedFlags(launch)).flatMap(([id, value]) =>
        isBoolean(NXF_FLAGS[id]) ? [id] : [id, shellQuote(value)],
    );
    if (paramsFile) args.push("-params-file", paramsFile);
    return [launch.nextflow_cmd ?? "nextflow run", ...args].join(" ");
}

/** Query fields for Seqera Platform's quick launch, which only works for pipelines it can find on GitHub. */
export function seqeraFields(launch: Launch): Record<string, string> | undefined {
    if (!launch.pipeline?.startsWith("nf-core/")) return;
    const flags = changedFlags(launch);
    const fields: Record<string, string> = {
        pipeline: `https://github.com/${launch.pipeline}`,
        paramsText: JSON.stringify(changedParams(launch), null, 4),
        resume: String("-resume" in flags),
    };
    if (launch.revision) fields.revision = launch.revision;
    if (flags["-profile"]) fields.configProfiles = flags["-profile"];
    if (flags["-work-dir"]) fields.workDir = flags["-work-dir"];
    return fields;
}
