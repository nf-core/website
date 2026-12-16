# main_nf

#### `ModuleLint.main_nf(module: NFCoreComponent, fix_version: bool, registry: tuple[str, ...], progress_bar: Progress) → tuple[list[str], list[str]]{:python}`

Lint a `main.nf` module file

Can also be used to lint local module files,
in which case failures will be reported as warnings.

The following checks are performed:

## main_nf_module_granularity

The module must represent a single command
as `<tool>` or single subcommand with distinct functionality as
`<tool/subtool>`.

## main_nf_patch_reversible

If the module is patched, the patch must be reverse-applicable to the
current `main.nf` so the pre-patch content can be linted. A warning is
issued, and the remaining `main_nf` checks are skipped for this module,
if the patch is outdated or has been edited and can no longer be applied.

## main_nf_exists

The `main.nf` file must exist.

## deprecated_dsl2

The file must not contain deprecated DSL2 identifiers
(`initOptions`, `saveFiles`, `getSoftwareName`, `getProcessName`,
`publishDir`).

## main_nf_script_outputs

The process must have an `output:` block.

## main_nf_container

When both a `singularity` and a `docker` container
are specified, their tags must reference the same software version. A warning
is issued if they do not match. Modules using the newer docker-only format
(no singularity container) skip this check.

## singularity_tag

A Singularity container must be resolvable via
`nextflow inspect -profile singularity`. The check fails if none can be
resolved or if it falls back to a docker container that has an automatic
singularity equivalent, i.e., `quay.io/biocontainers/` or
`community.wave.seqera.io/`.
It is skipped for modules listed under `singularity` in `.github/skip_nf_test.json`.

## oras_singularity_tag

The resolved Singularity container must not be
served over the `oras://` scheme; it should be a plain `https://` URL.
The check fails if an `oras://` container is used.

## main_nf_script_shell

Exactly one of `script:`, `shell:`, or `exec:`
blocks must be present.

## main_nf_shell_template

If a `shell:` block is used, it must call
a `template`.

## main_nf_meta_output

If `meta` is present in the module inputs, it
must also appear in at least one output channel.

## main_nf_version_topic

The module should emit software versions using
a `topic: versions` output. A warning is issued if no such topic is found.

## main_nf_version_emit

The number of `topic: versions` outputs must
equal the number of `emit:` outputs whose name starts with `versions`.
A warning is issued if a legacy YAML-based `versions` emit is used instead
of a topic output.

## process_standard_label

Process labels should follow the standard format. A warning is issued if a
legacy label is used. Allowed standard labels are `process_cpus_single`,
`process_cpus_low`, `process_cpus_medium`, `process_cpus_high`,
`process_mem_xlow`, `process_mem_low`, `process_mem_medium`,
`process_mem_high`, `process_mem_xhigh`, `process_mem_xxhigh`,
`process_time_short`, `process_time_medium`, `process_time_long`.
Legacy labels are `process_single`, `process_low`, `process_medium`,
`process_high`, `process_long`, `process_low_memory` and
`process_high_memory`. A warning is also issued if two labels set the same
resource (CPUs, memory or time), since one would silently override the other.
