# schema_references

#### `PipelineLint.schema_references() → dict[str, list[str]]{:python}`

Check that the pipeline’s JSON schemas are linked from `nextflow_schema.json`, with valid paths.

nf-schema only validates the file given to a parameter, such as a sample sheet,
when the parameter links to a JSON schema with the `schema` keyword in `nextflow_schema.json`.
Other tools that read the pipeline schema, such as Seqera Platform, find these schemas the same way.

Links are followed from `nextflow_schema.json` and from the schemas it links to.
A JSON file counts as a JSON schema if it mentions `json-schema.org`, as in the `$schema` of a JSON schema.
Only schemas in `assets/` and its subdirectories have to be linked.

- Failure: If a JSON schema in `assets/` is not linked with `schema`.
  Link it from the parameter it validates, or delete it if the pipeline doesn’t use it.
- Failure: If a `schema` path is absolute. Paths are relative to the pipeline root:
  nf-schema 3.1.0 and later look for an absolute path such as `/assets/schema_input.json`
  at the root of the filesystem.
- Failure: If a `schema` path points to a file that doesn’t exist.

Some schemas can’t be linked, for example when the pipeline chooses one of several schemas
for a parameter at runtime. List these in `.nf-core.yml`:

```yaml
lint:
  schema_references:
    - assets/schema_input_genome.json
    - assets/schema_input_reads.json
```
