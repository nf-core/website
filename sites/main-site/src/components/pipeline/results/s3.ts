// Browser-side access to the public nf-core-awsmegatests bucket, which allows cross-origin GETs
// (Access-Control-Allow-Origin: *). Replaces the server-side @aws-sdk/client-s3 listing that
// ResultsLayout.astro used to run on every request.

export const BUCKET = "nf-core-awsmegatests";
export const BUCKET_URL = `https://${BUCKET}.s3.eu-west-1.amazonaws.com`;

export interface S3File {
    key: string;
    /** Name relative to the listed folder. */
    name: string;
    size: number;
    lastModified: Date;
}

export interface S3Folder {
    prefix: string;
    /** Name relative to the listed folder, with trailing slash. */
    name: string;
}

export interface S3Listing {
    folders: S3Folder[];
    files: S3File[];
}

interface S3Page extends S3Listing {
    /** Token for the next page, or null if this was the last one. */
    nextToken: string | null;
}

/** Public download URL of the object `key`. */
export function fileUrl(key: string): string {
    return `${BUCKET_URL}/${key}`;
}

/** URL of one ListObjectsV2 page for the "folder" `prefix` (which must end in "/"). */
function listUrl(prefix: string, continuationToken?: string | null): string {
    const url = new URL(BUCKET_URL + "/");
    url.searchParams.set("list-type", "2");
    url.searchParams.set("prefix", prefix);
    url.searchParams.set("delimiter", "/");
    if (continuationToken) url.searchParams.set("continuation-token", continuationToken);
    return url.toString();
}

/** Parses one ListObjectsV2 XML response. */
function parsePage(xml: string, prefix: string): S3Page {
    const doc = new DOMParser().parseFromString(xml, "application/xml");
    const text = (el: Element | Document, tag: string) => el.getElementsByTagName(tag)[0]?.textContent ?? "";

    const files = [...doc.getElementsByTagName("Contents")]
        .map((c) => ({
            key: text(c, "Key"),
            size: Number(text(c, "Size")),
            lastModified: new Date(text(c, "LastModified")),
        }))
        // S3 "folders" can have a zero-byte placeholder object named like the folder itself.
        .filter((f) => f.key !== prefix)
        .map((f) => ({ ...f, name: f.key.slice(prefix.length) }));

    const folders = [...doc.getElementsByTagName("CommonPrefixes")].map((p) => {
        const folderPrefix = text(p, "Prefix");
        return { prefix: folderPrefix, name: folderPrefix.slice(prefix.length) };
    });

    const truncated = text(doc, "IsTruncated") === "true";
    return { folders, files, nextToken: truncated ? text(doc, "NextContinuationToken") : null };
}

/**
 * Lists everything directly inside `prefix` (a "folder", ending in "/"). S3 returns at most
 * 1000 entries per response, so large folders come back over several pages.
 */
export async function listFolder(prefix: string): Promise<S3Listing> {
    const folders: S3Folder[] = [];
    const files: S3File[] = [];
    let token: string | null = null;

    do {
        const response = await fetch(listUrl(prefix, token));
        if (!response.ok) throw new Error(`S3 listing failed: HTTP ${response.status}`);
        const page = parsePage(await response.text(), prefix);
        folders.push(...page.folders);
        files.push(...page.files);
        token = page.nextToken;
    } while (token);

    return { folders, files };
}
