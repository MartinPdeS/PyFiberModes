#!/bin/sh
# Export the two icon sizes from the light wordmark.
set -eu
cd "$(dirname "$0")"
assets=source/_static
rsvg-convert -i fiber -w 128 images/logo-light.svg -o "$assets/favicon.png"
rsvg-convert -i fiber -w 448 images/logo-light.svg -o "$assets/thumbnail.png"
