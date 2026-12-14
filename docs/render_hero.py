"""Generate the homepage illustration from the LP21 transverse field."""

from pathlib import Path
import contourpy
import numpy as np
from PyFiberModes import LP21, load_fiber
from PyFiberModes.units import ureg


def main():
    """Draw signed field contours on a schematic section of the SMF28 core."""
    fiber = load_fiber(fiber_name="SMF28", wavelength=850 * ureg.nm)
    radius = fiber.first_layer.radius_out.m_as("um")
    field = fiber.get_mode_field(mode=LP21, limit=8 * ureg.um, n_point=401)
    amplitude = field.Ex().m_as("V/m").real
    amplitude /= np.max(np.abs(amplitude))
    # The dashed core circle sets the transverse scale. Only the inner
    # cladding is shown, and the axial length is schematic.
    axis = np.linspace(-8, 8, field.n_point) * 112 / radius
    contours = contourpy.contour_generator(x=axis, y=-axis, z=amplitude.T)
    layers = ['''<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 600 478" role="img">
<title>LP21 at 850 nm</title>
<desc>Signed electric field on a projected fiber cross section. The dashed circle marks the core.</desc>
<defs>
<pattern id="grid" width="16" height="16" patternUnits="userSpaceOnUse"><circle cx="8" cy="8" r=".8" fill="#709aca" opacity=".36"/></pattern>
<linearGradient id="glass" x2="0" y2="1">
<stop stop-color="#57d8ff" stop-opacity=".52"/><stop offset=".09" stop-color="#287dff" stop-opacity=".35"/>
<stop offset=".24" stop-color="#83beff" stop-opacity=".37"/><stop offset=".32" stop-color="#0e4b98" stop-opacity=".32"/>
<stop offset=".7" stop-color="#0a214c" stop-opacity=".51"/><stop offset=".96" stop-color="#2467ff" stop-opacity=".35"/>
<stop offset="1" stop-color="#6cffff" stop-opacity=".52"/></linearGradient>
<linearGradient id="scale"><stop stop-color="#ffec94"/><stop offset=".2" stop-color="#ff8143"/><stop offset=".5" stop-color="#0a1736"/><stop offset=".8" stop-color="#0bbbf7"/><stop offset="1" stop-color="#9cfff1"/></linearGradient>
<radialGradient id="face"><stop stop-color="#081328"/><stop offset=".83" stop-color="#0a1e42"/><stop offset="1" stop-color="#174887"/></radialGradient>
<clipPath id="window"><circle r="152"/></clipPath>
</defs>
<rect x="4" y="5" width="592" height="468" rx="26" fill="#081529"/>
<rect x="4" y="5" width="592" height="468" rx="26" fill="url(#grid)"/>
<g transform="translate(300 212) rotate(18)" stroke="#68dfff">
<ellipse cx="-134" rx="116" ry="152" fill="#103369" fill-opacity=".4"/>
<path d="M-134 -152H134V152H-134A116 152 0 0 1 -134 -152" fill="url(#glass)"/>
<g opacity=".43" fill="none">
<ellipse cx="-134" rx="85" ry="112" stroke-dasharray="5 5"/>
<path d="M-134 -112H134M-134 112H134" stroke-dasharray="5 5"/>
<path d="M-134 -142H134M-134 142H134M-214 -65H104M-214 65H104"/>
</g>
<g transform="translate(134 0) scale(.76 1)">
<circle r="156" fill="#1e6bc0" stroke-width="2"/>
<circle r="152" fill="url(#face)" stroke="#bcefff"/>
<g clip-path="url(#window)" stroke-width=".8">''']
    palettes = {
        -1: ("#542049", "#9d3152", "#db4151", "#fb6547", "#ff914c", "#ffc360", "#ffec94"),
        1: ("#123471", "#1450b9", "#047de3", "#00aaf7", "#16d5f8", "#3aecdf", "#9cfff1"),
    }
    for sign, colors in palettes.items():
        for level, color in zip((.1, .2, .35, .5, .65, .8, .93), colors, strict=True):
            for line in contours.lines(sign * level):
                assert np.allclose(line[0], line[-1])
                points = line[::3]
                path = " ".join(f"{x:.1f},{y:.1f}" for x, y in points)
                layers.append(f'<path d="M{path}Z" fill="{color}" stroke="{color}"/>')
    layers.append('''</g>
<circle r="112" fill="none" stroke="#fff" stroke-dasharray="5 5" stroke-width="1.6"/>
</g></g>
<g font-family="Arial, sans-serif" fill="#edf6ff">
<text x="34" y="52" font-weight="700" font-size="24">LP₂₁</text>
<text x="566" y="51" text-anchor="end" fill="#aad2ff" font-size="17">SMF28  ·  850 nm</text>
<path d="M36 356H146L342 295" fill="none" stroke="#b7daff" stroke-width="1.4"/>
<text x="36" y="347" font-size="16">Core radius</text>
<text x="36" y="380" font-size="19" font-weight="600">4.1 µm</text>
<rect x="28" y="414" width="544" height="43" rx="10" fill="#0c203c" stroke="#325376"/>
<text x="46" y="441" font-size="16">Eₓ / max |Eₓ|</text>
<rect x="204" y="424" width="345" height="8" rx="4" fill="url(#scale)"/>
<g font-size="14" text-anchor="middle"><text x="204" y="449">−1</text><text x="376" y="449">0</text><text x="549" y="449">+1</text></g>
</g></svg>''')
    destination = Path(__file__).parent / "source" / "_static" / "guided-mode.svg"
    destination.write_text("\n".join(layers) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
