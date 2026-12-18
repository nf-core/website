// Edits a nextflow_schema.json in place. Assumes the nf-core layout: params in `properties`, or one level
// deep in groups under `definitions` / `$defs`, with IDs unique across both.

export interface Param {
    type?: string;
    title?: string;
    description?: string;
    help_text?: string;
    default?: unknown;
    fa_icon?: string;
    hidden?: boolean;
    enum?: (string | number)[];
    pattern?: string;
    format?: string;
    mimetype?: string;
    schema?: string;
    minimum?: number;
    maximum?: number;
    properties?: Record<string, Param>;
    required?: string[];
    [key: string]: unknown;
}

export interface Schema extends Param {
    definitions?: Record<string, Param>;
    $defs?: Record<string, Param>;
    allOf?: { $ref?: string }[];
}

/** Display order: groups (each with its params), then ungrouped params. */
export interface Layout {
    groups: { id: string; params: string[] }[];
    params: string[];
}

export const PARAM_TYPES = ["string", "number", "integer", "boolean"];
const ICON_RE = /^fa[a-z -]+$/;

export const defsKey = (schema: Schema) => (Object.hasOwn(schema, "definitions") ? "definitions" : "$defs");
const groupsOf = (schema: Schema) => schema[defsKey(schema)] ?? {};
const has = (obj: object | undefined, key: string) => !!obj && Object.hasOwn(obj, key);
export const isGroup = (param: Param) => param.type === "object" || has(param, "properties");

export function getLayout(schema: Schema): Layout {
    return {
        groups: Object.entries(groupsOf(schema))
            .filter(([, group]) => isGroup(group))
            .map(([id, group]) => ({ id, params: Object.keys(group.properties ?? {}) })),
        params: Object.keys(schema.properties ?? {}),
    };
}

/** The object holding `id` in its `properties`: the schema itself or a group. */
export function findParent(schema: Schema, id: string): Param | undefined {
    if (has(schema.properties, id)) return schema;
    return Object.values(groupsOf(schema)).find((group) => has(group.properties, id));
}

export function findParam(schema: Schema, id: string): Param | undefined {
    return findParent(schema, id)?.properties?.[id] ?? (has(groupsOf(schema), id) ? groupsOf(schema)[id] : undefined);
}

export const isRequired = (schema: Schema, id: string) => !!findParent(schema, id)?.required?.includes(id);

/** A group counts as hidden when it has params and all of them are hidden. */
export function isGroupHidden(group: Param): boolean {
    const params = Object.values(group.properties ?? {});
    return params.length > 0 && params.every((param) => param.hidden);
}

/**
 * Rebuilds `properties`, the groups and `allOf` in the order given by `layout` (which uses the current IDs),
 * renaming IDs per `renamed`. A required param stays required wherever it moves.
 */
export function applyLayout(schema: Schema, layout: Layout, renamed: Record<string, string> = {}) {
    const key = defsKey(schema);
    const oldGroups = groupsOf(schema);
    const containers = [schema, ...Object.values(oldGroups)];
    const params = Object.fromEntries(containers.flatMap((c) => Object.entries(c.properties ?? {})));
    const required = new Set(containers.flatMap((c) => c.required ?? []));
    const newId = (id: string) => renamed[id] ?? id;
    const fill = (target: Param, ids: string[]) => {
        target.properties = Object.fromEntries(ids.map((id) => [newId(id), params[id]]));
        target.required = ids.filter((id) => required.has(id)).map(newId);
    };

    fill(schema, layout.params);
    const groups: Record<string, Param> = {};
    for (const { id, params: ids } of layout.groups) {
        groups[newId(id)] = oldGroups[id];
        fill(groups[newId(id)], ids);
    }
    // Definitions that aren't parameter groups are kept as they are.
    for (const [id, def] of Object.entries(oldGroups)) {
        if (!isGroup(def)) groups[id] = def;
    }
    schema[key] = groups;
    const refPrefix = `#/${key}/`;
    schema.allOf = [
        ...layout.groups.map(({ id }) => ({ $ref: refPrefix + newId(id) })),
        ...(schema.allOf ?? []).filter((entry) => !entry.$ref?.startsWith(refPrefix)),
    ];
    cleanSchema(schema);
}

/** Drops empty keys, as the schema is written out after every change. */
export function cleanSchema(schema: Schema) {
    const key = defsKey(schema);
    for (const target of [schema, ...Object.values(groupsOf(schema))]) {
        if (target.properties && Object.keys(target.properties).length === 0) delete target.properties;
        if (target.required?.length === 0) delete target.required;
        for (const param of Object.values(target.properties ?? {})) cleanParam(param);
    }
    if (schema.allOf?.length === 0) delete schema.allOf;
    if (schema[key] && Object.keys(schema[key]).length === 0) delete schema[key];
}

function cleanParam(param: Param) {
    for (const key of ["description", "help_text", "fa_icon"]) {
        if (param[key] === "") delete param[key];
    }
    if (["", false, "false", null, "null"].includes(param.default as string)) delete param.default;
}

/** Returns an error message if `id` can't be used for a (renamed) param or group. */
export function validateId(schema: Schema, id: string, oldId?: string): string | undefined {
    const isObject = oldId !== undefined && findParam(schema, oldId)?.type === "object";
    if (!isObject && !/^[a-zA-Z0-9_]+$/.test(id)) return "Parameter ID must be just alphanumeric / underscores";
    if (findParam(schema, id)) return "New parameter ID is a duplicate";
}

/** Returns an error message if the param's default doesn't fit its other settings. */
export function validateParam(param: Param): string | undefined {
    const value = param.default;
    if (param.type === "integer" || param.type === "number") {
        if (typeof param.minimum === "number" && parseFloat(String(value)) < param.minimum) {
            return `Default value "${value}" must be greater than or equal to minimum value: ${param.minimum}`;
        }
        if (typeof param.maximum === "number" && parseFloat(String(value)) > param.maximum) {
            return `Default value "${value}" must be less than or equal to maximum value: ${param.maximum}`;
        }
    }
    if (value === undefined || value === "") return;
    if (param.type === "number" && String(parseFloat(String(value))) !== String(value)) {
        return `Default value "${value}" is not a number`;
    }
    if (param.type === "integer" && String(parseInt(String(value))) !== String(value)) {
        return `Default value "${value}" is not an integer`;
    }
    if (Array.isArray(param.enum) && !param.enum.includes(value as string | number)) {
        return `Default value "${value}" must be one of the Enumerated values: ${param.enum.join(", ")}`;
    }
    if (param.pattern && !new RegExp(param.pattern).test(String(value))) {
        return `Default value "${value}" must match the parameter pattern regex: ${param.pattern}`;
    }
}

/** Sets `key` from a form field (empty removes it), coercing the default to the param's type. Returns an error, or nothing on success. */
export function setParamValue(schema: Schema, id: string, key: string, raw: string): string | undefined {
    const param = findParam(schema, id)!;
    const updated: Param = { ...param };
    const value = raw.trim();
    if (value === "") delete updated[key];
    else updated[key] = value;

    if (key === "type") {
        if (value === "boolean") updated.default = String(param.default).toLowerCase() === "true";
        if (value !== "string") delete updated.pattern;
        if (value !== "number" && value !== "integer") {
            delete updated.minimum;
            delete updated.maximum;
        }
        // An old default that doesn't fit the new type is dropped rather than rejected.
        if (validateParam(updated)) delete updated.default;
    }
    if (key === "default" && updated.type === "boolean") updated.default = value.toLowerCase() === "true";
    const error = validateParam(updated);
    if (error) return error;
    const parsed = updated.default;
    if (typeof parsed === "string" && parsed !== "") {
        if (updated.type === "integer") updated.default = parseInt(parsed);
        if (updated.type === "number") updated.default = parseFloat(parsed);
    }

    for (const k of Object.keys(param)) if (!has(updated, k)) delete param[k];
    Object.assign(param, updated);
    cleanParam(param);
}

/** Renames a param, or a group from its new title. Returns an error, or nothing on success. */
export function renameItem(schema: Schema, oldId: string, input: string): string | undefined {
    const param = findParam(schema, oldId)!;
    const group = isGroup(param);
    const newId = group
        ? input
              .trim()
              .toLowerCase()
              .replace(/[^a-z0-9_]+/g, "_")
              .replace(/^_+|_+$/g, "")
        : input.trim();
    const error = newId === oldId ? undefined : validateId(schema, newId, oldId);
    if (error) return error;
    if (group) param.title = input.trim();
    if (newId !== oldId) applyLayout(schema, getLayout(schema), { [oldId]: newId });
}

export function setRequired(schema: Schema, id: string, required: boolean) {
    const parent = findParent(schema, id)!;
    const others = (parent.required ?? []).filter((r) => r !== id);
    parent.required = required ? [...others, id] : others;
    cleanSchema(schema);
}

/** Hides or shows a param, or every param in a group. */
export function setHidden(schema: Schema, id: string, hidden: boolean) {
    const param = findParam(schema, id)!;
    for (const target of isGroup(param) ? Object.values(param.properties ?? {}) : [param]) {
        if (hidden) target.hidden = true;
        else delete target.hidden;
    }
}

export function deleteItem(schema: Schema, id: string) {
    const layout = getLayout(schema);
    const group = layout.groups.find((g) => g.id === id);
    if (group) {
        // The group's params are kept, ungrouped.
        layout.params.push(...group.params);
        layout.groups = layout.groups.filter((g) => g !== group);
        applyLayout(schema, layout);
        delete groupsOf(schema)[id];
        cleanSchema(schema);
        return;
    }
    for (const list of [layout.params, ...layout.groups.map((g) => g.params)]) {
        if (list.includes(id)) list.splice(list.indexOf(id), 1);
    }
    applyLayout(schema, layout);
}

/** Moves a param into `group` (null: ungrouped) at `index`, or a group to position `index`. */
export function moveItem(schema: Schema, id: string, group: string | null, index: number) {
    const layout = getLayout(schema);
    const groupIndex = layout.groups.findIndex((g) => g.id === id);
    if (groupIndex !== -1) {
        const [moved] = layout.groups.splice(groupIndex, 1);
        layout.groups.splice(index > groupIndex ? index - 1 : index, 0, moved);
    } else {
        const lists = [layout.params, ...layout.groups.map((g) => g.params)];
        const from = lists.find((list) => list.includes(id))!;
        const to = group === null ? layout.params : layout.groups.find((g) => g.id === group)!.params;
        const fromIndex = from.indexOf(id);
        from.splice(fromIndex, 1);
        to.splice(from === to && index > fromIndex ? index - 1 : index, 0, id);
    }
    applyLayout(schema, layout);
}

/** Moves a param or group one place up (-1) or down (1) within its list. */
export function shiftItem(schema: Schema, id: string, by: -1 | 1) {
    const layout = getLayout(schema);
    const groupIndex = layout.groups.findIndex((g) => g.id === id);
    if (groupIndex !== -1) return moveItem(schema, id, null, Math.max(0, groupIndex + (by === 1 ? 2 : -1)));
    const group = layout.groups.find((g) => g.params.includes(id));
    const list = group?.params ?? layout.params;
    const index = list.indexOf(id);
    moveItem(schema, id, group?.id ?? null, Math.max(0, index + (by === 1 ? 2 : -1)));
}

function uniqueId(schema: Schema, prefix: string): [string, number] {
    let n = 1;
    while (findParam(schema, `${prefix}_${n}`)) n++;
    return [`${prefix}_${n}`, n];
}

/** Adds a new param at the top of the ungrouped params and returns its ID. */
export function addParam(schema: Schema): string {
    const [id] = uniqueId(schema, "new_param");
    const layout = getLayout(schema);
    schema.properties = { [id]: { type: "string", description: "", default: "" }, ...schema.properties };
    applyLayout(schema, { ...layout, params: [id, ...layout.params] });
    return id;
}

/** Adds a new group at the top and returns its ID. */
export function addGroup(schema: Schema): string {
    const [id, n] = uniqueId(schema, "new_group");
    const key = defsKey(schema);
    const layout = getLayout(schema);
    schema[key] = {
        ...schema[key],
        [id]: { title: `New Group ${n}`, type: "object", description: "", default: "", properties: {} },
    };
    applyLayout(schema, { ...layout, groups: [{ id, params: [] }, ...layout.groups] });
    return id;
}

/** Removes `fa_icon` values that aren't plain Font Awesome classes and returns the offending values. */
export function removeInvalidIcons(schema: Schema): string[] {
    const removed: string[] = [];
    const items = [
        ...Object.values(groupsOf(schema)),
        ...[schema, ...Object.values(groupsOf(schema))].flatMap((c) => Object.values(c.properties ?? {})),
    ];
    for (const item of items) {
        if (typeof item.fa_icon === "string" && item.fa_icon.trim() && !ICON_RE.test(item.fa_icon)) {
            removed.push(item.fa_icon);
            delete item.fa_icon;
        }
    }
    return removed;
}
