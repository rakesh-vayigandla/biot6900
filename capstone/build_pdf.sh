#!/usr/bin/env bash
# Rebuild Capstone_Report.pdf from Capstone_Report.md.
# -V document-css=false is required: without it pandoc's default template emits
# @media print { body { font-size: 12pt } }, which silently overrides report.css
# and makes the page count unresponsive to typography.
# +implicit_figures is required for the ![caption](img) syntax to produce <figcaption>.
set -euo pipefail
cd "$(dirname "$0")"
pandoc Capstone_Report.md -f gfm+implicit_figures -t html5 --standalone \
       -V document-css=false -o .build_tmp.html
python3 - <<'PY'
h = open(".build_tmp.html").read()
h = h.replace("</head>", "<style>\n%s\n</style>\n</head>" % open("report.css").read())
open(".build_tmp.html", "w").write(h)
PY
"/Applications/Google Chrome.app/Contents/MacOS/Google Chrome" --headless=old --disable-gpu \
  --no-pdf-header-footer --virtual-time-budget=15000 \
  --print-to-pdf="Capstone_Report.pdf" "file://$PWD/.build_tmp.html" 2>/dev/null
rm -f .build_tmp.html
python3 -c "
import re; b=open('Capstone_Report.pdf','rb').read()
print('Capstone_Report.pdf: %d pages, %.0f KB' % (len(re.findall(rb'/Type\s*/Page[^s]', b)), len(b)/1024))"
