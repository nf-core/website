---
# Copied from docs/ReferencesExtension.md of nf-core/nf-core-utils 0.8.0 by .github/workflows/add-nf-core-utils-docs.yml: edit it there
title: References Extension Guide
shortTitle: References Extension Guide
weight: 3
parentWeight: 3
md_github_url: https://github.com/nf-core/nf-core-utils/blob/main/docs/ReferencesExtension.md
---

# References Extension Guide

The References Extension simplifies genome reference and annotation file management in Nextflow pipelines. It provides intelligent parameter resolution that seamlessly handles both user-provided files and standardized reference collections like iGenomes, making your pipelines more flexible and user-friendly.

## 1. Overview

Managing reference files is a common challenge in bioinformatics pipelines. Users might provide:

- Custom reference files via parameters
- References from standardized collections (iGenomes)
- Mixed approaches depending on the analysis

The References Extension solves this by providing a unified interface that automatically resolves the appropriate reference source based on user input and pipeline configuration.

### 1.1. Core Capabilities

The extension provides:

- `getGenomeAttribute()`: reads one attribute of the selected genome from `params.genomes` (see [1.2](#12-migration-from-legacy-systems)).
- `genomeExistsError(genome)`: aborts the pipeline when `genome` is not a key of `params.genomes`.
- `getReferencePath()`, `getReferenceMetadata()`, `getReferenceAttribute()` and `getReferences()`: resolve references from a references datasheet (see [2.1](#21-reference-datasheet-resolution)).

### 1.2. Migration from Legacy Systems

This function is used to retrieve genome attributes in the nf-core TEMPLATE.

It retrieves a specific attribute (such as `fasta`, `gtf`, or index paths) for the selected genome from the `params.genomes` map. It is useful for pipelines that support multiple genomes and need to access reference files or metadata for the currently selected genome.

**Function Signature**

```groovy
Object getGenomeAttribute(String attribute)
```

**Parameters**

| Parameter   | Type   | Required | Description                                                  |
| ----------- | ------ | -------- | ------------------------------------------------------------ |
| `attribute` | String | Yes      | The attribute name to retrieve (e.g. 'fasta', 'gtf', 'star') |

**Return Value**

Returns the value of the requested attribute for the selected genome, or `null` if not found.

**Example**

```groovy title="nextflow.config"
params {
    genome = 'GRCh38'
    genomes {
        GRCh38 {
            fasta = 's3://bucket/genome.fa'
            gtf   = 's3://bucket/genes.gtf'
        }
    }
}
```

```nextflow
include { getGenomeAttribute } from 'plugin/nf-core-utils'

workflow {
    fasta = getGenomeAttribute('fasta') // 's3://bucket/genome.fa'
    star  = getGenomeAttribute('star')  // null: GRCh38 has no 'star'
}
```

### 1.3. Genome Key Check

:::warning{title="Beta"}
This function is beta. Its arguments and output may change in a minor
release. See [ADR-0003](https://github.com/nf-core/nf-core-utils/blob/main/docs/adr/0003-beta-functions.md).
:::

`genomeExistsError()` replaces the template's `genomeExistsError()` helper. It reads `genomes` from the pipeline params.

```groovy
void genomeExistsError(String genome)
```

It does nothing when `genome` is unset (or the string `'null'`), or `params.genomes` is missing or empty. Otherwise, if `genome` is not a key of `params.genomes`, it throws an `AbortOperationException` that names the genome and lists the available keys.

```nextflow
include { genomeExistsError } from 'plugin/nf-core-utils'

workflow {
    genomeExistsError(params.genome)
}
```

`getReferences()` runs this check itself (see [2.1](#21-reference-datasheet-resolution)).

## 2. Core Functions Reference

### 2.1. Reference Datasheet Resolution

A [references datasheet](https://github.com/nf-core/references-datasheets) describes one genome. Its keys are pipeline reference parameter names.

```groovy
String getReferencePath(Map args)
// args: references, genome, igenomesIgnore, datasheetPath

Map getReferenceMetadata(Map args)
// args: rows (required)

Object getReferenceAttribute(Map args)
// args: param (required), datasheet, genomeMap, genomeKey

Map getReferences(Map args)
// args: schema (required), rows, params, ignore

List<String> getReferenceNames(Map args)
// args: schema (required), ignore (default ['genome', 'id'])
```

Missing arguments default to `null`. An unknown argument name throws an `IllegalArgumentException`.

`getReferencePath()` returns the datasheet to load:

| Input                                 | Result                         |
| ------------------------------------- | ------------------------------ |
| `references` set                      | `references`                   |
| `genome` set and `igenomesIgnore` set | `<datasheetPath>/<genome>.yml` |
| otherwise                             | `null`                         |

It throws if `references` and `genome` are both set, or if it needs `datasheetPath` and none is given. A `genome` of `null`, `''` or `'null'` counts as unset, so `--genome null` turns off a default genome.

`getReferenceMetadata()` takes the output of `samplesheetToList()` and returns the genome's non-empty values as a map. It throws unless the datasheet holds exactly one genome. Map every property of the datasheet schema to `meta`; other properties are dropped.

`getReferenceAttribute()` returns `datasheet[param]`, else `genomeMap[genomeKey][param]`, else `null`. An empty datasheet value also falls back to the genome config.

> [!WARNING]
> `getReferenceMetadata()` and `getReferenceAttribute()` are deprecated: use `getReferences()`, which resolves every reference param in one call and never falls back from a datasheet to the genome config. They will be removed once the igenomes config files are dropped.

:::warning{title="Beta"}
`getReferences()` and `getReferenceNames()` are beta. Their arguments and
output may change in a minor release. See [ADR-0003](https://github.com/nf-core/nf-core-utils/blob/main/docs/adr/0003-beta-functions.md).
:::

`getReferences()` resolves every param that `getReferenceNames()` lists for the datasheet schema, with the same `ignore`. For each name, `null` in `params` means unset, `false` turns that reference off, and any other value wins; the command-line text `'null'` and `'false'` read the same. Otherwise `rows` is the only source when given, and `params.genomes[params.genome]` when not: a datasheet never falls back to the genome config. Without `rows`, it aborts like `genomeExistsError()` when `params.genome` is not a key of `params.genomes`. List config-only params in the schema too, so the schema stays the one list of reference params. `getReferenceNames()` returns that list, skipping the `meta` names in `ignore` (default `['genome', 'id']`, which name the genome itself). `getReferences()` reads those names, plus `genome` and `genomes`, from `params`, so pass it all of `params`.

```nextflow
include { getReferencePath  } from 'plugin/nf-core-utils'
include { getReferences     } from 'plugin/nf-core-utils'
include { samplesheetToList } from 'plugin/nf-schema'

workflow {
    def schema = "${projectDir}/assets/schema_references.json"
    def reference_path = getReferencePath(
        references: params.references,
        genome: params.genome,
        igenomesIgnore: params.igenomes_ignore,
        datasheetPath: params.references_datasheets_path,
    )
    def references = getReferences(
        schema: schema,
        rows: reference_path ? samplesheetToList(reference_path, schema) : null,
        params: params,
    )
}
```

Resolve references once, during pipeline initialisation, and pass the values to workflows as inputs. A `params.x = ...` assignment inside a workflow does not reach included files or config closures.

## 3. Best Practices

### 3.1. Reference Organization

:::tip{title="Parameter Naming"}
Use consistent parameter names across your pipeline:

- `params.fasta` for genome sequences
- `params.gtf` for gene annotations
- `params.bed12` for BED format annotations
- `params.{tool}_index` for tool-specific indices

:::

## 4. Takeaway

The References Extension provides a powerful, flexible system for managing genome references in Nextflow pipelines:

1. **Unified Interface**: Single functions handle both custom files and reference collections
2. **Smart Resolution**: Automatic parameter precedence with user override support
3. **iGenomes Integration**: Seamless integration with standardized reference collections
4. **Pipeline Flexibility**: Users can mix custom and standard references as needed

## 5. What's Next?

- Explore **[NfCore Utilities](NfCoreUtilities.md)** for comprehensive pipeline utilities
- Learn about **[NextflowPipelineExtension](NextflowPipelineExtension.md)** for core pipeline functions
- Check out the utility documentation in `utilities/` for specialized functions
