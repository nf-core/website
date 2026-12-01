#!/usr/bin/env bash
# Prints, as a JSON array, the sub-sites to build: every sites/* folder except main-site, which the
# workflows always build. Shared by .github/workflows/deploy-cloudflare.yml and preview-build.yml.
#
#   bin/changed-sites.sh < paths   the sub-sites affected by the changed file paths on stdin
#   bin/changed-sites.sh --all     every sub-site
#   bin/changed-sites.sh a b ...   the named sub-sites (fails on an unknown name)
#
# Change detection carries over the `ignore` rules from each site's old netlify.toml: shared code
# rebuilds every site, otherwise a site rebuilds when its own folder or its data file changes.
set -euo pipefail

SHARED='^(sites/main-site/src/(components|layouts|styles|icons|assets|config)/|sites/main-site/utils/|bin/satteri/|astro\.config\.base\.mjs$|package(-lock)?\.json$)'

# Data files a sub-site is built from, besides its own folder.
data_files() {
    case $1 in
        configs | pipeline-results | pipelines | stickers) echo '|public/pipelines\.json$' ;;
        modules-subworkflows) echo '|public/components\.json$' ;;
    esac
}

all=()
for dir in "$(dirname "$0")"/../sites/*/; do
    dir=${dir%/} && dir=${dir##*/}
    if [[ $dir != main-site ]]; then all+=("$dir"); fi
done

selected=()
if [[ ${1-} == --all ]]; then
    selected=("${all[@]}")
elif (($#)); then
    for s in "$@"; do
        [[ " ${all[*]} " == *" $s "* ]] || { echo "Unknown site: $s (expected one of: ${all[*]})" >&2; exit 1; }
    done
    selected=("$@")
else
    changed=$(cat)
    if grep -qE "$SHARED" <<<"$changed"; then
        selected=("${all[@]}")
    else
        for s in "${all[@]}"; do
            if grep -qE "^(sites/$s/$(data_files "$s"))" <<<"$changed"; then selected+=("$s"); fi
        done
    fi
fi

jq -cn '$ARGS.positional' --args ${selected[@]+"${selected[@]}"}
