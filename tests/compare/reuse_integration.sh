#!/bin/bash
# Makes a new output folder that holds only what the pipeline needs to resume after integration.
#   bash tests/compare/reuse_integration.sh <finished folder> <new folder>
set -eu
from="$1"; to="$2"
[ -e "$to" ] && { echo "$to already exists"; exit 1; }
mkdir -p "$to/multisample_integration"
for x in "$from"/* "$from"/.scdapp_resume; do
  case "$(basename "$x")" in multisample_integration|*.html|*.Rmd|*_files|comps.csv) ;; *) cp -cR "$x" "$to/" ;; esac
done
for x in "$from"/multisample_integration/*; do
  case "$(basename "$x")" in
    compositional_*|differential*|overrepresentation_*|pathwayanalysis_*) ;;
    *) cp -cR "$x" "$to/multisample_integration/" ;;
  esac
done
