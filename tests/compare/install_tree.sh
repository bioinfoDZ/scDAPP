#!/bin/bash
# Installs the working tree, or a commit, into a library folder of its own.
#   bash tests/compare/install_tree.sh <library> [commit]
set -e
lib="$1"; src=$(mktemp -d); mkdir -p "$lib"
if [ -n "$2" ]; then git archive "$2" | tar -x -C "$src"
else git ls-files -co --exclude-standard -- DESCRIPTION NAMESPACE LICENSE R data inst man | tar -c -T - | tar -x -C "$src"; fi
R CMD INSTALL --no-docs --no-multiarch --no-test-load --library="$lib" "$src" > "$lib/install.log" 2>&1 || { tail -20 "$lib/install.log"; exit 1; }
rm -rf "$src"; echo "installed $(Rscript -e "cat(as.character(packageVersion('scDAPP', '$lib')))") into $lib"
