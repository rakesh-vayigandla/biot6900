#!/usr/bin/env bash
# Rebuild Portfolio3_T2D_Clinical_AI_Application.pdf from the markdown.
# -V document-css=false is required: without it pandoc's default template emits
# @media print { body { font-size: 12pt } }, which silently overrides report.css
# and makes the page count unresponsive to typography.
set -euo pipefail
cd "$(dirname "$0")"
SRC=Portfolio3_T2D_Clinical_AI_Application
pandoc $SRC.md -f gfm+implicit_figures -t html5 --standalone \
       -V document-css=false -o .build_tmp.html
python3 - <<'PY'
h = open(".build_tmp.html").read()
h = h.replace("</head>", "<style>\n%s\n</style>\n</head>" % open("report.css").read())
open(".build_tmp.html", "w").write(h)
PY
"/Applications/Google Chrome.app/Contents/MacOS/Google Chrome" --headless=old --disable-gpu \
  --no-pdf-header-footer --virtual-time-budget=15000 \
  --print-to-pdf="$SRC.pdf" "file://$PWD/.build_tmp.html" 2>/dev/null
rm -f .build_tmp.html
python3 -c "
import re; b=open('$SRC.pdf','rb').read()
print('$SRC.pdf: %d pages, %.0f KB' % (len(re.findall(rb'/Type\s*/Page[^s]', b)), len(b)/1024))"
