import { test } from "node:test";
import assert from "node:assert/strict";
import { parse } from "yaml";
import {
    changedParams,
    getGroups,
    initialValues,
    nextflowCommand,
    paramsToYaml,
    seqeraFields,
    toAnswers,
    validateValue,
    withNextflowFlags,
    type Launch,
} from "./params.ts";
import type { Param, Schema } from "../schema-builder/schema.ts";

const pipelineSchema = (key: "$defs" | "definitions" = "$defs"): Schema => ({
    [key]: {
        unused: { properties: { nope: { type: "string" } } },
        second: { title: "Second", properties: { save: { type: "boolean", default: true, hidden: true } } },
        first: {
            title: "First",
            required: ["input"],
            properties: { input: { type: "string", pattern: "\\.csv$" }, cpus: { type: "integer", default: 4 } },
        },
    },
    allOf: [{ $ref: `#/${key}/first` }, { $ref: `#/${key}/second` }, { $ref: `#/${key}/missing` }],
    properties: { loose: { type: "number", default: 0.5 } },
});

const launch = (changes: Partial<Launch> = {}): Launch => ({
    status: "waiting_for_user",
    schema: withNextflowFlags(pipelineSchema()),
    nxf_flags: {},
    input_params: {},
    cli_launch: false,
    nextflow_cmd: "nextflow run nf-core/demo -r 1.0.0",
    pipeline: "nf-core/demo",
    revision: "1.0.0",
    ...changes,
});

const field = (param: Param, required = false, id = "x") => ({ id, param, required, hidden: false });

test("groups follow allOf, after the Nextflow flags and before ungrouped params", () => {
    for (const key of ["$defs", "definitions"] as const) {
        const groups = getGroups(withNextflowFlags(pipelineSchema(key)));
        assert.deepEqual(
            groups.map(({ title }) => title),
            ["Nextflow command-line flags", "First", "Second", "Ungrouped parameters"],
        );
    }
    assert.equal(getGroups(withNextflowFlags({ properties: { a: {} } })).length, 2);
});

test("the form starts with saved answers, then defaults, all as text", () => {
    const { schema } = launch();
    const values = initialValues(getGroups(schema), { nxf_flags: { "-resume": true }, input_params: { cpus: 8 } });
    assert.deepEqual(values, {
        "-name": "",
        "-profile": "",
        "-work-dir": "./work",
        "-resume": "true",
        input: "",
        cpus: "8",
        save: "true",
        loose: "0.5",
    });
    const answers = toAnswers(getGroups(schema), values, launch());
    assert.deepEqual(Object.keys(answers.nxf_flags), ["-name", "-profile", "-work-dir", "-resume"]);
    assert.deepEqual(Object.keys(answers.input_params), ["input", "cpus", "save", "loose"]);
});

test("validation", () => {
    assert.ok(validateValue(field({ type: "string" }, true), " "));
    assert.equal(validateValue(field({ type: "integer" }), ""), undefined);
    assert.ok(validateValue(field({ type: "integer" }), "1.5"));
    assert.ok(validateValue(field({ type: "number" }), "abc"));
    assert.equal(validateValue(field({ type: "number" }), "1e-5"), undefined);
    assert.ok(validateValue(field({ type: "number", minimum: 0 }), "-1"));
    assert.ok(validateValue(field({ type: "number", maximum: 1 }), "2"));
    assert.ok(validateValue(field({ type: "integer", enum: [1, 2] }), "3"));
    assert.equal(validateValue(field({ type: "integer", enum: [1, 2] }), "2"), undefined);
    // Unanchored, as in JSON Schema; and one JavaScript can't parse is ignored.
    assert.equal(validateValue(field({ type: "string", pattern: "\\.csv$" }), "a.csv"), undefined);
    assert.ok(validateValue(field({ type: "string", pattern: "\\.csv$" }), "a.tsv"));
    assert.equal(validateValue(field({ type: "string", pattern: "(?<" }), "a"), undefined);
});

test("patterns only apply to strings", () => {
    const pattern = "\\.bed$";
    assert.equal(validateValue(field({ type: "integer", default: 100, pattern }), "100"), undefined);
    const either = { type: ["string", "integer"], pattern } as unknown as Param;
    assert.equal(validateValue(field(either), "100"), undefined);
    assert.ok(validateValue(field(either), "a.txt"));
});

test("arrays and objects are validated and saved as JSON values", () => {
    const list: Param = { type: "array", default: ["a"] };
    assert.equal(validateValue(field(list), '["b"]'), undefined);
    assert.ok(validateValue(field(list), "b"));
    assert.ok(validateValue(field(list), "{}"));
    assert.ok(validateValue(field({ type: "object" }), "[]"));
    assert.equal(validateValue(field({ type: "array", default: "a,b" }), "a,b"), undefined);

    const schema: Schema = { properties: { list, map: { type: "object" } } };
    const groups = getGroups(schema);
    const values = { list: '["b"]', map: '{"k": 1}' };
    const { input_params } = toAnswers(groups, values, launch());
    assert.deepEqual(input_params, { list: ["b"], map: { k: 1 } });
    assert.deepEqual(changedParams(launch({ schema, input_params })), input_params);
    assert.deepEqual(changedParams(launch({ schema, input_params: { list: '["a"]', map: "" } })), {});
    assert.deepEqual(changedParams(launch({ schema, input_params: { list: "" } })), {});
});

test("answers that the form doesn't show are kept", () => {
    const { schema } = launch();
    const saved = { nxf_flags: { "-other": "x" }, input_params: { custom: { a: 1 }, cpus: 8 } };
    const groups = getGroups(schema);
    const answers = toAnswers(groups, { ...initialValues(groups, saved), cpus: "2" }, saved);
    assert.equal(answers.nxf_flags["-other"], "x");
    assert.deepEqual(changedParams(launch(answers)), { custom: { a: 1 }, cpus: 2 });
});

test("only changed params are written, with their schema type", () => {
    const { schema } = launch();
    const untouched = toAnswers(getGroups(schema), initialValues(getGroups(schema), launch()), launch());
    assert.deepEqual(changedParams(launch(untouched)), {});
    const input_params = { input: "a.csv", cpus: "8", save: "false", loose: "" };
    assert.deepEqual(changedParams(launch({ input_params })), { input: "a.csv", cpus: 8, save: false });
});

test("the YAML params file has the same values as the JSON one", () => {
    assert.equal(
        paramsToYaml({ input: "a.csv", cpus: 8, save: false, evalue: 1e-7 }),
        'input: "a.csv"\ncpus: 8\nsave: false\nevalue: 1.0e-7',
    );
    const params = {
        text: ['say "hi"', "it's", "a: b # c", "C:\\data\nnext", "no", "1.10", "", "*.{1,2}.fq", "é"],
        numbers: [0, -2, 0.5, 1e-7, 1.5e-7, 1e21],
        nested: { "a b": [{ c: null }], empty: {}, none: [] },
        no: "quoted key",
        "with-dash": true,
    };
    for (const version of ["1.1", "1.2"] as const) {
        assert.deepEqual(parse(paramsToYaml(params), { version }), params);
    }
});

test("the command has only changed flags, quoted for the shell", () => {
    const nxf_flags = { "-name": "", "-profile": "test,docker", "-work-dir": "./work", "-resume": "false" };
    assert.equal(nextflowCommand(launch({ nxf_flags })), "nextflow run nf-core/demo -r 1.0.0 -profile test,docker");
    assert.equal(
        nextflowCommand(launch({ nxf_flags: { "-work-dir": "it's; here", "-resume": "true" } }), "p.json"),
        `nextflow run nf-core/demo -r 1.0.0 -work-dir 'it'\\''s; here' -resume -params-file p.json`,
    );
});

test("the shell still expands ~ and variables in flags, but nothing else", () => {
    const quoted = (dir: string) =>
        nextflowCommand(launch({ nextflow_cmd: "", nxf_flags: { "-work-dir": dir } })).replace(" -work-dir ", "");
    assert.equal(quoted("$HOME/work"), '"$HOME"/work');
    assert.equal(quoted("${HOME}/my work"), `"\${HOME}"'/my work'`);
    assert.equal(quoted("~/work"), "~/work");
    assert.equal(quoted("a~/b"), "'a~/b'");
    assert.equal(quoted("$(id)"), "'$(id)'");

    const check = (value: string) => validateValue(field({ type: "string" }, false, "-work-dir"), value);
    for (const value of ["$HOME/work", "${HOME}/my work", "~/work"]) assert.equal(check(value), undefined);
    for (const value of ["$(id)", "`id`", '\\"; id', "${a:-b}"]) assert.ok(check(value), value);
});

test("Seqera Platform fields", () => {
    assert.equal(seqeraFields(launch({ pipeline: "/home/me/pipeline" })), undefined);
    const nxf_flags = { "-profile": "docker", "-work-dir": "./work", "-resume": "true" };
    assert.deepEqual(seqeraFields(launch({ nxf_flags })), {
        pipeline: "https://github.com/nf-core/demo",
        paramsText: "{}",
        resume: "true",
        revision: "1.0.0",
        configProfiles: "docker",
    });
});
