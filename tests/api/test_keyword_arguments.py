"""Enforce explicit selection of physical parameters in the public API."""

import ast
import inspect
import pickle
import pytest
from TypedUnit import ureg
import PyFiberModes as pfm
from PyFiberModes.fiber import get_fiber_from_delta_and_V0
from PyFiberModes.studio import Session


def test_public_callables_are_keyword_only():
    """Cover exported models, generated fields, modal methods and dataclasses."""
    for name in pfm.__all__:
        obj = getattr(pfm, name)
        if inspect.isfunction(obj):
            functions = [obj]
        elif inspect.isclass(obj) and obj is not pfm.Family and not issubclass(obj, Exception):
            functions = [
                getattr(obj, attribute) for attribute in vars(obj)
                if (attribute == "__init__" and obj is not pfm.RefractiveIndexModel)
                or (not attribute.startswith("_") and callable(getattr(obj, attribute)))
            ]
        else:
            continue
        for function in functions:
            if obj in (pfm.CartesianCoordinates, pfm.CylindricalCoordinates):
                # pybind11 exposes keyword-only markers in the generated signature.
                signature = function.__doc__.splitlines()[0]
                arguments = ast.parse(f"def {signature}: pass").body[0].args
                assert not arguments.posonlyargs and not arguments.vararg
                assert all(argument.arg == "self" for argument in arguments.args), signature
                continue
            for parameter in inspect.signature(function).parameters.values():
                if parameter.name not in {"self", "cls"}:
                    assert parameter.kind in (parameter.KEYWORD_ONLY, parameter.VAR_KEYWORD), (name, function, parameter)


def test_positional_calls_raise():
    """Reject valid physical quantities passed without parameter names."""
    wave = 1310 * ureg.nm
    with pytest.raises(TypeError):
        pfm.Fiber(wave)
    with pytest.raises(TypeError):
        pfm.Mode("LP", 0, 1)
    with pytest.raises(TypeError):
        pfm.load_fiber("SMF28", wavelength=wave)
    fiber = pfm.load_fiber(fiber_name="SMF28", wavelength=wave)
    with pytest.raises(TypeError):
        fiber.get_effective_index(pfm.LP01)
    assert pickle.loads(pickle.dumps(pfm.LP01)) == pfm.LP01


def test_required_design_inputs():
    """Require the exterior index and preserve the specified normalized frequency."""
    wave = 1064 * ureg.nm
    with pytest.raises(TypeError):
        pfm.FiberFactory(wavelength=wave).add_layer(name="core", index=1.5 * ureg.dimensionless)
    with pytest.raises(TypeError):
        get_fiber_from_delta_and_V0(delta=0.01, V0=3, wavelength=wave)
    with pytest.raises(TypeError):
        get_fiber_from_delta_and_V0(delta=0.01, V0=3, wavelength=wave, cladding_index=1.38)
    fiber = get_fiber_from_delta_and_V0(
        delta=0.01, V0=3, wavelength=wave, cladding_index=1.38 * ureg.dimensionless
    )
    assert fiber[1].refractive_index.magnitude == pytest.approx(1.38)
    assert fiber.V_number.magnitude == pytest.approx(3)


def test_studio_requires_view_inputs():
    """Reject under-specified sessions at construction and during JSON import."""
    with pytest.raises(TypeError, match="wavelength"):
        Session(catalog="SMF28")
    with pytest.raises(ValueError, match="wavelength_nm"):
        Session.from_dict(data={"catalog": "SMF28"})
    with pytest.raises(ValueError, match="catalog"):
        Session(wavelength=1310 * ureg.nm)
    for view, missing in (("Optimize", "target_index"), ("Propagation", "coupling")):
        with pytest.raises(ValueError, match=missing):
            Session.from_dict(data={"catalog": "SMF28", "wavelength_nm": 1310, "view": view})
    with pytest.raises(ValueError, match="propagation_length"):
        Session(catalog="SMF28", wavelength=1310 * ureg.nm, view="Propagation", coupling=50 / ureg.m)
    session = Session.from_dict(data={"catalog": "SMF28", "wavelength_nm": 1310})
    assert session.target_index is None and session.coupling is None
    assert Session.from_dict(data=session.to_dict()) == session
