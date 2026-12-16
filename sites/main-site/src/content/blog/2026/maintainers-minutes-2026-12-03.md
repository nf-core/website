---
title: "Maintainers Minutes: August - December 2026"
subtitle: "Keeping you informed of the latest maintainers discussions"
pubDate: 2026-12-14T10:00:00+01:00
headerImage: "/assets/images/blog/maintainers-minutes-2024-07-26/maintainers-wide.png"
headerImageAlt: "Cartoon yellow rubber duck with nf-core logo badge on its body with the nf-core logo."
embedHeaderImage: false
authors:
  - "maxulysse"
label:
  - "maintainers"
---

The 'Maintainers Minutes' aims to give further insight into the workings of the [nf-core maintainers team](/governance#maintainers) by providing brief summaries of the monthly team meetings.

## Overview

After the summer break, the maintainers met four times: end of August, before and after the October Barcelona hackathon, and early December.

Major topics covered in this period:

- Pipeline proposals and RFCs
- Agentic coding and nf-core
- Modules guidelines
- Team organisation
- Record types and the new Nextflow syntax
- Feedback for the Nextflow developers
- nf-core-utils and nft-utils
- Hackathon March 2027

### Pipeline proposals and RFCs

We are getting many new pipeline proposals.
We will look into how other maintainers and nf-core contributors can help sort them out, and every maintainer is encouraged to review the proposals in their field.

### Agentic coding and nf-core

#### RFC on agents

The [agents RFC](https://github.com/nf-core/proposals/issues/141), led by Igor, is progressing.

#### nf-migrate

[nf-migrate](https://github.com/Skitionek/nf-migrate) was used to open automated template merge PRs on several pipelines.
We will announce such large automated changes in advance.

#### AI-generated PRs, issues and comments

The volume of AI-generated PRs, issues, comments and pipeline proposals keeps growing.
Our position stays the same as in June, with a few more points:

- We are not against AI, but please disclose it
- Keep it as small and as concise as possible
- Humans are responsible for the actions of their agents

### Modules guidelines

#### `nextflow.config` in modules

Some modules use a `nextflow.config` file to document their usage.
These files are not surfaced anywhere. `meta.yml` (rendered on the website and the CLI) and tests are better places to show unusual usage patterns.
Subworkflow `meta.yml` files also do not seem to be linted properly, which needs a look in nf-core/tools.

#### Random seeds

The current default is deterministic.
We should allow non-deterministic behaviour too, but the seed must always be recorded and propagated.
The [random seed specifications](/docs/specifications/components/modules/input-output-options#random-seed) now let modules take an optional seed input.
Recording and propagating the seed still needs to be documented.

#### Multi-command modules

We like the [samtools multi-command module](https://github.com/nf-core/modules/pull/13127), but it needs guardrails and documentation before we can merge it.
Resource requirements (CPU and memory) and support for subworkflows still need to be assessed.

#### Massive module updates

Some contributors, assisted by agents, open a massive number of PRs on nf-core/modules.
If we ever want to update modules just for the sake of updating, we will set up an automation for it.
Opening so many PRs this way is a waste of reviewers' time.
Kevin has since updated the [modules PR template](https://github.com/nf-core/modules/blob/master/.github/PULL_REQUEST_TEMPLATE.md), which now asks which pipeline the PR is for, and why.

#### Module templates

[Templates](https://docs.seqera.io/nextflow/process#template) in modules should only be used for small scripts.
Anything bigger should be packaged, as stated in the [script inclusion specifications](/docs/specifications/components/modules/general#script-inclusion).

#### Prefix interpolation

Nearly every module interpolates `${prefix}` into the script.
Modules should not guard against unsafe prefixes or other formats.
The pipeline should check them upstream.
A guideline about it is still to be written.

#### Containers

We discussed where to host containers for tools not available on conda, whether Seqera containers, `quay.io/nf-core` or personal repositories.
There are more and more allowed custom registries.
The list should be kept as small as possible, which is better for security and pushes people towards Bioconda.

#### Replacing `collectFile`

Replacing `collectFile` with a [custom write module](https://github.com/nf-core/modules/pull/13758) is under discussion, with open memory concerns.

### Team organisation

- We need an onboarding and offboarding checklist for maintainers, starting with a check of the current maintainers list
- An nf-core/tools release fixed security issues
- We need to sort out `TMPDIR`

### Record types and the new Nextflow syntax

The Barcelona hackathon brought a lot of discussion about meta-pipelines and record types, which resulted in the [types and records blog post](/blog/2026/types-and-records).
TL;DR:

- One single fat record for the input
- One single fat record for the output
- Files are typed as `Path`, `Path?`, `List<Path>` or `Bag<Path>`
- `<tool>_args` replaces `ext.args`

There are no plans or enforcement for record types yet, and the timeline is still undetermined.
The specifications are discussed in [nf-core/website#4527](https://github.com/nf-core/website/pull/4527).

### Feedback for the Nextflow developers

We agreed to gather feedback on the coming Nextflow updates, to share with the Nextflow developers.

They also asked how the `nextflow` CLI should handle pipeline composition and pipelines in the registry ([nextflow-io/nextflow#8015](https://github.com/nextflow-io/nextflow/pull/8015), [nextflow-io/nextflow#8129](https://github.com/nextflow-io/nextflow/pull/8129)).

- The purpose of the `-g` flag was unclear to us
- We wondered whether `install` works like `nf-core modules install`
- Most of us only ever use `nextflow run`

Like most people, we are never super happy with change, but we think it is going in the right direction.

### nf-core-utils and nft-utils

- nf-core-utils (citations on the fly, references) needs a 1.0.0 release before it can go in the pipeline template, and replace the utils subworkflows
- [nft-utils 2.0.1](https://github.com/nf-core/nft-utils/releases/tag/2.0.1) is now released
  - [`extract()`](/nft-utils#extract---extract-an-archive) replaces `curlAndExtract()`, and optionally downloads and decompresses archives
  - Module tests should decompress test data with it, not with the `GUNZIP`, `UNTAR`, `UNZIP` or `XZ_DECOMPRESS` modules, as described in the [modules testing specifications](/docs/specifications/components/modules/testing#input-data) and the [testing tutorial](/docs/developing/tutorials/writing-nf-core-modules/6-testing#compressed-test-data)

### Hackathon March 2027

The next [hackathon](/events/2027/hackathon-march-2027) is coming in March 2027.
We discussed projects, local sites and the clean-up before it.

We also discussed how to deal with AI during the hackathon, for example with human-only issues.
Hackathons are about people working together, not about generating large numbers of PRs with AI.
Maxime has since discussed it with the outreach and core teams, and [extending the AI policy](https://github.com/nf-core/website/pull/4609) to cover hackathons is in review.

### End

That's all folks! Stay tuned for the next Maintainers Minutes.

\- :heart: from your #maintainers team!
