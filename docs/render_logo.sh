#!/bin/sh
# Render the wordmark and its icon with librsvg, without system fonts.
set -eu
cd "$(dirname "$0")"
assets=source/_static
rsvg-convert -w 1953 logo.svg -o "$assets/logo.png"
sed 's/#10254a/#edf6ff/g; s/#007bae/#4ddedc/g' logo.svg | rsvg-convert -w 1953 -o "$assets/logo-dark.png"
rsvg-convert -i fiber -w 128 logo.svg -o "$assets/favicon.png"
rsvg-convert -i fiber -w 448 logo.svg -o "$assets/thumbnail.png"
