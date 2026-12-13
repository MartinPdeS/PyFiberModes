from TypedUnit import ureg
from PyFiberModes import LP11, load_fiber

for wavelength_nm in (850, 1310, 1550):
    fiber = load_fiber(fiber_name="SMF28", wavelength=wavelength_nm * ureg.nm)
    modes = fiber.find_modes(families=("LP",), max_nu=3, max_m=2)
    print(wavelength_nm, "nm", *modes)

cutoff = fiber.get_mode_cutoff_wavelength(mode=LP11)
print(f"LP11 cutoff = {cutoff.to('nm').magnitude:.1f} nm")
