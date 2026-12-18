import { test } from "node:test";
import assert from "node:assert/strict";
import {
    addGroup,
    addParam,
    deleteItem,
    getLayout,
    moveItem,
    renameItem,
    setParamValue,
    setRequired,
    shiftItem,
    type Schema,
} from "./schema.ts";

const fixture = (): Schema => ({
    $schema: "https://json-schema.org/draft/2020-12/schema",
    type: "object",
    $defs: {
        input_output_options: {
            title: "Input/output options",
            type: "object",
            required: ["input"],
            properties: { input: { type: "string" }, outdir: { type: "string" } },
        },
        other: { title: "Other", type: "object", properties: { foo: { type: "boolean" } } },
    },
    allOf: [{ $ref: "#/$defs/input_output_options" }, { $ref: "#/$defs/other" }],
    properties: { loose: { type: "integer", default: 1 } },
});

test("moving a required param into another group keeps it required there", () => {
    const schema = fixture();
    moveItem(schema, "input", "other", 1);
    assert.deepEqual(getLayout(schema).groups[1].params, ["foo", "input"]);
    assert.deepEqual(schema.$defs!.other.required, ["input"]);
    assert.equal(schema.$defs!.input_output_options.required, undefined);
});

test("reordering groups rewrites allOf with the schema's own definitions key", () => {
    const schema = fixture();
    shiftItem(schema, "other", -1);
    assert.deepEqual(schema.allOf, [{ $ref: "#/$defs/other" }, { $ref: "#/$defs/input_output_options" }]);
    const legacy = { definitions: { g: { type: "object", properties: { a: {} } } } } as Schema;
    shiftItem(legacy, "a", 1);
    assert.deepEqual(legacy.allOf, [{ $ref: "#/definitions/g" }]);
});

test("renaming keeps key order and required flags", () => {
    const schema = fixture();
    assert.equal(renameItem(schema, "input", "samplesheet"), undefined);
    assert.deepEqual(Object.keys(schema.$defs!.input_output_options.properties!), ["samplesheet", "outdir"]);
    assert.deepEqual(schema.$defs!.input_output_options.required, ["samplesheet"]);
    assert.match(renameItem(schema, "outdir", "loose")!, /duplicate/);
    assert.match(renameItem(schema, "outdir", "bad-id")!, /alphanumeric/);
    renameItem(schema, "other", "My Group!");
    assert.equal(schema.$defs!.my_group.title, "My Group!");
    assert.deepEqual(schema.allOf![1], { $ref: "#/$defs/my_group" });
});

test("deleting a group keeps its params, ungrouped", () => {
    const schema = fixture();
    deleteItem(schema, "input_output_options");
    assert.deepEqual(getLayout(schema).params, ["loose", "input", "outdir"]);
    assert.deepEqual(schema.required, ["input"]);
    assert.deepEqual(schema.allOf, [{ $ref: "#/$defs/other" }]);
});

test("defaults are validated and coerced to the param type", () => {
    const schema = fixture();
    assert.match(setParamValue(schema, "loose", "default", "1.5")!, /not an integer/);
    assert.equal(setParamValue(schema, "loose", "default", "7"), undefined);
    assert.equal(schema.properties!.loose.default, 7);
    setParamValue(schema, "foo", "default", "True");
    assert.equal(schema.$defs!.other.properties!.foo.default, true);
    setParamValue(schema, "foo", "default", "False");
    assert.equal("default" in schema.$defs!.other.properties!.foo, false);
});

test("new params and groups get unique IDs at the top", () => {
    const schema = fixture();
    assert.equal(addParam(schema), "new_param_1");
    assert.equal(addParam(schema), "new_param_2");
    assert.deepEqual(getLayout(schema).params, ["new_param_2", "new_param_1", "loose"]);
    assert.equal(addGroup(schema), "new_group_1");
    assert.equal(getLayout(schema).groups[0].id, "new_group_1");
    setRequired(schema, "new_param_1", true);
    assert.deepEqual(schema.required, ["new_param_1"]);
});
