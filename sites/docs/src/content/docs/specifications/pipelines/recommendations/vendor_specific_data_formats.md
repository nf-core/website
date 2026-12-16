---
title: Vendor-specific data formats
subtitle: Accept vendor formats where need, and offer an open format entry point alongside
shortTitle: Vendor-specific and open data formats
menue:
  main:
    weight: 250
---

The key words "MUST", "SHOULD" and "MAY" are to be interpreted as described in [RFC
2119](https://tools.ietf.org/html/rfc2119).

## Recommendations

:::info{title="Rationale"}
Software needed for vendor specific data format processing can be distributed with special licenses or for
non-commercial purposes only. In order to make nf-core pipelines more accessible we propose to also implement open data
format entry points.
:::

1. Pipelines MAY accept vendor-specific formats (for example Oxford Nanopore Technologies (ONT) POD5 or Illumina BCL) when a step needs information only they hold, such as raw signal for basecalling.
2. Pipelines that accept a vendor-specific format SHOULD also accept the same data in an open format (BAM, CRAM, FASTQ).
3. Open format inputs MUST join the vendor path at the matching step and share all downstream steps.
4. The documentation MUST list the steps skipped and the analyses unavailable for open-format inputs.
5. Outputs SHOULD use open formats, following [File formats](https://nf-co.re/docs/specifications/pipelines/recommendations/file_formats).

## Example: ONT POD5 and BAM

The ONT POD5 basecalling tool [Dorado](https://github.com/nanoporetech/dorado) is released under the Oxford Nanopore
Technologies PLC. Public License Version 2.0. It allows use for research purposes only: internal research not aimed at commercial advantage, with grant-funded and sponsored research allowed. The pipeline MUST state this in its documentation. Users who cannot accept these terms can use the BAM entry point and run everything after basecalling.

POD5 (raw signal) MAY be the default input. Unaligned BAM from Dorado, e.g generated using [EPI2ME
workflows](https://github.com/epi2me-labs), also see [industry-standard
workflows](https://nf-co.re/docs/specifications/pipelines/recommendations/industry_standards), can be the open
data format entry point and skips basecalling.
BAM inputs cannot be re-basecalled and hold modified bases only if `MM`/`ML` tags are present.
Pipelines SHOULD check for these tags when modification calling is requested.
