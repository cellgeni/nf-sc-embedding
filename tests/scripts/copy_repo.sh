#!/usr/bin/env bash
# Copies the repository into .nf-test-shards/<name> and prints the copy's path: each nf-test job runs in a copy of its
# own. nf-test deletes the scripts of every test it parsed when it exits, including those another job is about to run;
# it finds no tests under a linked folder; and its scan stops on unreadable files, such as Claude Code's .claude
# placeholders. Run from the repository root.
set -euo pipefail

name=${1:?usage: tests/scripts/copy_repo.sh <name>}
dest=$PWD/.nf-test-shards/$name
mkdir -p "$dest"
rsync -a --delete \
    --exclude /.git --exclude /.claude --exclude /.dev --exclude /.nextflow --exclude '/.nextflow.log*' \
    --exclude /.nf-test --exclude /.nf-test-shards --exclude /nf-work --exclude /work --exclude '/results*' \
    --exclude /tests/logs \
    ./ "$dest/"
echo "$dest"
