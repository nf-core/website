import { S3Client, ListObjectsV2Command, GetObjectCommand } from "@aws-sdk/client-s3";

/**
 * Creates an anonymous S3 client for public bucket access
 */
export function createS3Client() {
  return new S3Client({
    region: "eu-west-1",
    signer: { sign: async (request) => request },
    credentials: {
      accessKeyId: "",
      secretAccessKey: "",
    },
  });
}

// One client for all requests, so connections are pooled and reused
const s3 = createS3Client();

const MEGATESTS_BUCKET = "nf-core-awsmegatests";
const resultsPrefix = (pipelineName, commitSha) => `${pipelineName}/results-${commitSha}/`;

/**
 * Lists all objects with a given prefix from S3, throwing on S3 errors
 * @param {string} bucketName - S3 bucket name
 * @param {string} prefix - Object key prefix
 * @param {string} [delimiter] - Optional delimiter for folder-like structure
 * @returns {Promise<{bucketContents: Array, commonPrefixes: Array}>} Object containing Contents and CommonPrefixes arrays
 */
async function listS3Objects(bucketName, prefix, delimiter) {
  let bucketContents = [];
  let commonPrefixes = [];
  let isTruncated = true;
  let continuationToken;

  while (isTruncated) {
    const response = await s3.send(
      new ListObjectsV2Command({
        Bucket: bucketName,
        Prefix: prefix,
        Delimiter: delimiter,
        ContinuationToken: continuationToken,
      }),
    );

    if (response.KeyCount === 0) {
      break;
    }

    if (response.Contents) {
      bucketContents.push(...response.Contents);
    }

    if (response.CommonPrefixes) {
      commonPrefixes.push(...response.CommonPrefixes);
    }

    isTruncated = response.IsTruncated ?? false;
    continuationToken = response.NextContinuationToken;
  }

  return { bucketContents, commonPrefixes };
}

/**
 * Fetches all objects with a given prefix from S3, returning empty arrays on S3 errors
 * @param {string} bucketName - S3 bucket name
 * @param {string} prefix - Object key prefix
 * @param {string} [delimiter] - Optional delimiter for folder-like structure
 * @returns {Promise<{bucketContents: Array, commonPrefixes: Array}>} Object containing Contents and CommonPrefixes arrays
 */
export async function fetchS3Objects(bucketName, prefix, delimiter) {
  try {
    return await listS3Objects(bucketName, prefix, delimiter);
  } catch (error) {
    console.warn(`Failed to fetch S3 objects for prefix ${prefix}:`, error);
    return { bucketContents: [], commonPrefixes: [] };
  }
}

/**
 * Fetches and parses CO2 footprint summary file from S3 for a given pipeline and commit SHA
 * @param {string} pipelineName - Name of the pipeline (e.g., 'rnaseq')
 * @param {string} commitSha - Git commit SHA for the release
 * @returns {Promise<{filename: string, co2e_emissions: number|null, energy_consumption: number|null}|null>} CO2 footprint data object with filename, co2e_emissions, and energy_consumption, or null if not found
 */
export async function fetchCO2FootprintFiles(pipelineName, commitSha) {
  console.log(`Fetching CO2 footprint files for ${pipelineName} ${commitSha}`);
  const bucketName = MEGATESTS_BUCKET;
  const prefix = resultsPrefix(pipelineName, commitSha);

  const { bucketContents } = await fetchS3Objects(bucketName, prefix);

  // Filter for CO2 footprint summary file matching the pattern
  const co2FootprintFile = bucketContents.find((file) => {
    const fileName = file.Key?.split("/").pop() || "";
    return /co2footprint_summary_.*\.txt$/.test(fileName);
  });
  console.log(`CO2 footprint file found: ${co2FootprintFile?.Key}`);

  if (!co2FootprintFile) {
    return null;
  }

  try {
    const response = await s3.send(
      new GetObjectCommand({
        Bucket: bucketName,
        Key: co2FootprintFile.Key,
      }),
    );

    // Read the stream and convert to string
    const bodyContents = await response.Body?.transformToString();

    if (!bodyContents) {
      return null;
    }

    // Parse CO2e emissions and energy consumption
    const co2Match = bodyContents.match(/CO2e emissions:\s*([\d.]+)\s*g/);
    const energyMatch = bodyContents.match(/Energy consumption:\s*([\d.]+)\s*Wh/);

    const fileName = co2FootprintFile.Key?.split("/").pop() || "";

    return {
      filename: fileName,
      co2e_emissions: co2Match ? parseFloat(co2Match[1]) : null,
      energy_consumption: energyMatch ? parseFloat(energyMatch[1]) : null,
    };
  } catch (error) {
    console.warn(`Failed to fetch CO2 footprint file ${co2FootprintFile.Key}:`, error);
    return null;
  }
}

/**
 * @typedef {{report: string, status: string, error?: string}} MegatestRun
 * @typedef {{status: "success" | "failed" | "unknown" | "no_report", runs: MegatestRun[]}} MegatestStatus
 */

/**
 * Fetches the AWS megatest status of a pipeline release from the Nextflow execution reports on S3.
 * Reports are looked up in `pipeline_info/` of the results folder, or of its direct subfolders if it has none
 * (e.g. rnaseq runs each test configuration with its own outdir). Per folder, only the latest launch is kept.
 * Reports already parsed in `previous` are not downloaded again.
 * @param {string} pipelineName - Name of the pipeline (e.g., 'rnaseq')
 * @param {string} commitSha - Git commit SHA of the release
 * @param {MegatestStatus|null} [previous] - Megatest status of the previous build
 * @returns {Promise<MegatestStatus|null|undefined>} null if the release has no results, `previous` if listing the
 * results failed (so an S3 error doesn't look like no results)
 */
export async function fetchMegatestStatus(pipelineName, commitSha, previous) {
  const bucketName = MEGATESTS_BUCKET;
  const prefix = resultsPrefix(pipelineName, commitSha);
  const previousRuns = previous?.runs ?? [];
  let listings;
  try {
    const { bucketContents, commonPrefixes } = await listS3Objects(bucketName, prefix, "/");
    if (bucketContents.length === 0 && commonPrefixes.length === 0) {
      return null;
    }
    const subDirs = commonPrefixes.map((p) => p.Prefix);
    const runDirs = subDirs.includes(`${prefix}pipeline_info/`) ? [prefix] : subDirs;
    listings = await Promise.all(
      runDirs.map((dir) => listS3Objects(bucketName, `${dir}pipeline_info/execution_report`)),
    );
  } catch (error) {
    console.warn(`Failed to list AWS megatest results ${prefix}, keeping the previous status:`, error);
    return previous;
  }
  const reports = listings.flatMap(({ bucketContents: files }) => {
    // Start time from the file name (e.g. `execution_report_2026-09-23_13-00-35.html`), else the upload time
    const starts = files.map(({ Key, LastModified }) => {
      const [, day, h, m, s] = Key.match(/(\d{4}-\d\d-\d\d)_(\d\d)-(\d\d)-(\d\d)\.html$/) ?? [];
      return day ? Date.parse(`${day}T${h}:${m}:${s}Z`) : LastModified.getTime();
    });
    const latestStart = Math.max(...starts);
    return files.filter((_, i) => latestStart - starts[i] < 5 * 60 * 1000).map((file) => file.Key.slice(prefix.length));
  });

  const runs = await Promise.all(
    reports.map(async (report) => {
      const cached = previousRuns.find((run) => run.report === report && run.status !== "unknown");
      if (cached) {
        return cached;
      }
      try {
        // The status banner is near the top of the report, so only fetch the first 512 kB
        const response = await s3.send(
          new GetObjectCommand({ Bucket: bucketName, Key: prefix + report, Range: "bytes=0-524287" }),
        );
        const html = (await response.Body?.transformToString()) ?? "";
        const outcome = html.match(/Workflow execution completed (un)?successfully/);
        if (!outcome) {
          return { report, status: "unknown" };
        }
        if (!outcome[1]) {
          return { report, status: "success" };
        }
        // First non-empty line of the error message, without terminal colour codes (e.g. `\x1b[0;31m` or `[0;31m`)
        const error = html
          .match(/full error message was:<\/p>\s*<pre[^>]*>([\s\S]*?)<\/pre>/)?.[1]
          .replace(/\x1b?\[[0-9;]*m/g, "")
          .match(/\S.*/)?.[0];
        return { report, status: "failed", error: error?.trim().slice(0, 200) ?? "" };
      } catch (error) {
        console.warn(`Failed to fetch execution report ${prefix + report}:`, error);
        return { report, status: "unknown" };
      }
    }),
  );
  const status = ["failed", "unknown", "success"].find((s) => runs.some((run) => run.status === s)) ?? "no_report";
  return { status, runs };
}
