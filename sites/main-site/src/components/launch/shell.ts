// Everything that decides what a launch can put in a user's shell. nf-core/tools runs the command and flags in one,
// users copy them into one, and anyone can create a launch.

const VARIABLE = String.raw`\$(?:[A-Za-z_]\w*|\{[A-Za-z_]\w*\})`;
const UNSAFE_RE = new RegExp(String.raw`[\x60\\]|(?!${VARIABLE})\$`);
const EXPANDED_RE = new RegExp(String.raw`(^~(?=\/|$)|${VARIABLE})`);
const COMMAND_RE =
    /^nextflow run ([\p{L}\p{N}_./~][\p{L}\p{N}_./~:@+=,%-]*)(?: -r ([\p{L}\p{N}_.][\p{L}\p{N}_./@+=,%#-]*))?$/u;

/**
 * Whether nf-core/tools can safely run a Nextflow flag's value: it puts it in double quotes in a shell command.
 * Variables like $HOME are fine; command substitution, and backslashes that could end the quotes, are not.
 */
export const isSafeFlagValue = (value: string) => !UNSAFE_RE.test(value);

export const areSafeFlags = (flags: Record<string, unknown>) =>
    Object.entries(flags).every(
        ([flag, value]) =>
            /^-[a-zA-Z][\w-]*$/.test(flag) &&
            (typeof value === "string" ? isSafeFlagValue(value) : value === null || typeof value !== "object"),
    );

/** Whether the command only runs the pipeline and revision that the page shows. */
export function isSafeCommand(command: string, pipeline: string | null, revision: string | null): boolean {
    const [, target, commandRevision] = COMMAND_RE.exec(command) ?? [];
    if (!target) return false;
    // nf-core/tools can shorten a GitHub URL in `pipeline`, but not in the command.
    const repo = (name: string) => name.replace(/^https:\/\/github\.com\//, "").replace(/\.git$/, "");
    if (pipeline && repo(target) !== repo(pipeline)) return false;
    return !commandRevision || !revision || commandRevision === revision;
}

/** Quotes a value for the shell, which still expands a leading `~/` and variables like $HOME. */
export const shellQuote = (value: string) =>
    value
        .split(EXPANDED_RE)
        .map((part, i) => {
            // The odd parts are what the split matched.
            if (i % 2) return part === "~" ? part : `"${part}"`;
            return /^[\w./:,@%+=-]*$/.test(part) ? part : `'${part.replaceAll("'", `'\\''`)}'`;
        })
        .join("");
