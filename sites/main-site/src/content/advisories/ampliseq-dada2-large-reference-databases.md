---
title: Wrong DADA2 taxonomy with large reference databases in ampliseq
subtitle: assignTaxonomy returns wrong taxa without an error for some databases, including the default of 2.18.0 to 3.1.0
category: [pipelines]
type: data_corruption
severity: high
publishedDate: "2026-12-08"
reporter:
  - pragermh
  - erikrikarddaniel
reviewer:
  - d4straub
pipelines:
  - name: ampliseq
    versions:
      [
        "2.4.0",
        "2.4.1",
        "2.5.0",
        "2.6.0",
        "2.6.1",
        "2.7.0",
        "2.7.1",
        "2.8.0",
        "2.9.0",
        "2.10.0",
        "2.11.0",
        "2.12.0",
        "2.13.0",
        "2.14.0",
        "2.15.0",
        "2.16.0",
        "2.16.1",
        "2.17.0",
        "2.18.0",
        "3.0.0",
        "3.1.0",
      ]
modules:
subworkflows:
configuration:
nextflowVersions:
nextflowExecutors:
softwareDependencies:
references:
  - title: DADA2 issue
    description: The bug in assignTaxonomy
    url: https://github.com/benjjneb/dada2/issues/2222
  - title: DADA2 fix
    description: Proposed fix, not merged
    url: https://github.com/benjjneb/dada2/pull/2223
  - title: ampliseq issue
    description: How the problem showed up, and the analysis
    url: https://github.com/nf-core/ampliseq/issues/1148
  - title: ampliseq workaround
    description: Pull request that works around the bug in the next release
    url: https://github.com/nf-core/ampliseq/pull/1154
---

# Issue

DADA2's `assignTaxonomy` treats every distinct header in the reference as a class.
With more than 65,535 classes, a 32-bit calculation overflows, and the classes above that number are scored with the data of other classes.
ASVs can get wrong taxa or `NA`, without any error or warning.

Results built on the DADA2 taxonomy, such as taxon filtering, barplots, differential abundance and R objects, carry the error over.

In a re-annotation of 170,151 16S ASVs, the share classified only to kingdom was 3.8% with `sbdi-gtdb=R10-RS226-2` and 7.4% with `sbdi-gtdb=R11-RS232-1`.

## Am I affected?

You are affected if you used DADA2 taxonomic classification with one of these databases.
The file `dada2/ref_taxonomy*.txt` in the results names the database.

| `--dada_ref_taxonomy`                               | Releases        | Distinct headers |
| --------------------------------------------------- | --------------- | ---------------: |
| `sbdi-gtdb` or `sbdi-gtdb=R11-RS232-1`, the default | 2.18.0 to 3.1.0 |           74,001 |
| `gtdb` or `gtdb=R11-RS232`                          | 2.18.0 to 3.1.0 |           93,770 |
| `gtdb=R10-RS226` (`gtdb` in 2.14.0 to 2.17.0)       | 2.14.0 to 3.1.0 |           77,310 |
| `coidb` or `coidb=221216`                           | 2.5.0 to 3.1.0  |          161,614 |

A database given with `--dada_ref_tax_custom` is affected in any release if it has more than 65,535 distinct headers.

`midori2-co1` (releases 2.4.0 to 3.0.0) is probably affected too.
Its file is no longer available, so its headers could not be counted, but later MIDORI2 releases have several times more than the limit.

The other pre-configured DADA2 databases are below the limit, and other classifiers, such as SINTAX, are not affected.

# Resolution

Repeat the taxonomic classification of affected runs:

- For `sbdi-gtdb`, use `--dada_ref_taxonomy sbdi-gtdb=R10-RS226-2`.
- For `gtdb`, use `--dada_ref_taxonomy gtdb=R09-RS220`.
- For `coidb`, use SINTAX with `--sintax_ref_taxonomy coidb --skip_dada_taxonomy` (2.6.0 or later).
- For a custom database, end the headers at genus and give the species with `--dada_ref_tax_custom_sp`.

`--cut_dada_ref_taxonomy` is not a reliable way around the bug: it removes references without a primer match, which may or may not bring the number of headers below the limit.

The next ampliseq release ends the headers of large pre-configured databases at genus, so species then come only from exact matches.
It stops with an error for a custom database above the limit.
