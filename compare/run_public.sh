#!/bin/sh
# Download the public data sets (compare/public_data.R, if not done yet) and
# run compare/run.sh on each; the reports go to compare/public/<name>/report.txt.
# Exits with status 1 if any comparison finds a difference in DE calls.
#
#   compare/run_public.sh
#
# SPDX-License-Identifier: GPL-2.0-or-later
here=$(cd "$(dirname "$0")" && pwd)
[ -f "$here/public/montgomery_cheung/samples.tsv" ] || ${RSCRIPT:-Rscript} "$here/public_data.R" || exit 1
status=0
for d in pasilla GSE60450 pickrell montgomery_cheung; do
    if "$here/run.sh" "$here/public/$d/counts.tsv" "$here/public/$d/samples.tsv" > "$here/public/$d/report.txt" 2>&1; then
        echo "$d: every DE call is the same"
    else
        echo "$d: DIFFERENCES or an error, see compare/public/$d/report.txt"
        status=1
    fi
done
exit $status
