// Browser side of src/worker/build-cache.ts, shared by the launch page and the schema builder.

const UNREACHABLE = "The nf-core website could not be reached.";

/** Fetches JSON, or throws the server's error message unless the response has one of `statuses`. */
async function request(url: string, statuses: string[], init?: RequestInit) {
    const response = await fetch(url, init).catch(() => null);
    const result = await response?.json().catch(() => null);
    if (!statuses.includes(result?.status)) throw new Error(result?.message ?? UNREACHABLE);
    return result;
}

/** Loads a saved build, or throws an error with a message for the user. */
export const fetchBuild = (path: string, id: string, statuses: string[]) =>
    request(`${path}?id=${encodeURIComponent(id)}&api=true`, statuses);

/** Saves a build and returns its `web_url`, or throws an error with a message for the user. */
export async function postBuild(path: string, fields: Record<string, string>): Promise<string> {
    const body = new URLSearchParams({ ...fields, api: "true" });
    // The typo is part of the API.
    return (await request(path, ["recieved"], { method: "POST", body })).web_url;
}
