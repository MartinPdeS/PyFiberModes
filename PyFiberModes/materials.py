"""Pluggable refractive-index models used by fiber configuration loading."""

from collections.abc import Callable, Mapping
from dataclasses import dataclass, field
from typing import Protocol, runtime_checkable
from PyFiberModes import _solver
from PyFiberModes.units import Length, RefractiveIndex, in_units, ureg


@runtime_checkable
class RefractiveIndexModel(Protocol):
    """Provide a refractive index at a vacuum wavelength."""

    def refractive_index(self, *, wavelength: Length) -> RefractiveIndex:
        """Return the refractive index at ``wavelength`` in meters."""
        ...


@dataclass(frozen=True, slots=True, kw_only=True)
class ConstantIndex:
    """Represent a wavelength-independent refractive index."""

    value: RefractiveIndex

    def __post_init__(self) -> None:
        """Require a positive finite dimensionless refractive-index quantity."""
        in_units(value=self.value, unit="dimensionless", name="value", shape=(), positive=True)

    def refractive_index(self, *, wavelength: Length) -> RefractiveIndex:
        """Return the constant index after validating the wavelength."""
        in_units(value=wavelength, unit="meter", name="wavelength", shape=(), positive=True)
        return self.value.to("dimensionless")


@dataclass(frozen=True, slots=True, kw_only=True)
class FusedSilica:
    """Evaluate fused silica with the Malitson Sellmeier coefficients."""

    def refractive_index(self, *, wavelength: Length) -> RefractiveIndex:
        """Return fused-silica index for a wavelength expressed in meters."""
        wavelength = in_units(value=wavelength, unit="meter", name="wavelength", shape=(), positive=True).magnitude
        return ureg.Quantity(_solver.silica(wavelength), "dimensionless")


@dataclass(frozen=True, slots=True, kw_only=True)
class CallableIndex:
    """Adapt a plain wavelength-to-index callable to the material protocol."""

    function: Callable[[Length], RefractiveIndex]

    def refractive_index(self, *, wavelength: Length) -> RefractiveIndex:
        """Evaluate the wrapped callable with a validated length quantity."""
        in_units(value=wavelength, unit="meter", name="wavelength", shape=(), positive=True)
        return in_units(value=self.function(wavelength), unit="dimensionless", name="refractive_index", shape=(), positive=True)


@dataclass(slots=True, kw_only=True)
class MaterialRegistry:
    """Resolve human-readable material names to refractive-index models."""

    models: dict[str, RefractiveIndexModel] = field(default_factory=dict)

    def __init__(
        self,
        *,
        models: Mapping[str, RefractiveIndexModel | Callable[[Length], RefractiveIndex]]
        | None = None,
    ) -> None:
        """Create a registry with built-in fused-silica aliases."""
        silica = FusedSilica()
        self.models = {"fused_silica": silica, "silica": silica}
        if models:
            for name, model in models.items():
                self.register(name=name, model=model)

    def register(
        self,
        *,
        name: str,
        model: RefractiveIndexModel | Callable[[Length], RefractiveIndex],
    ) -> None:
        """Register a model or callable under a normalized material name."""
        if not name.strip():
            raise ValueError("material name must not be empty")
        adapted = model if isinstance(model, RefractiveIndexModel) else CallableIndex(function=model)
        self.models[name.casefold()] = adapted

    def resolve(self, *, name: str) -> RefractiveIndexModel:
        """Return the model registered for ``name``."""
        try:
            return self.models[name.casefold()]
        except KeyError as error:
            available = ", ".join(sorted(self.models))
            raise KeyError(
                f"unknown material {name!r}; available materials: {available}"
            ) from error

    def refractive_index(self, *, name: str, wavelength: Length) -> RefractiveIndex:
        """Evaluate a named material at a vacuum wavelength."""
        in_units(value=wavelength, unit="meter", name="wavelength", shape=(), positive=True)
        index = self.resolve(name=name).refractive_index(wavelength=wavelength)
        return in_units(value=index, unit="dimensionless", name="refractive_index", shape=(), positive=True)


DEFAULT_MATERIALS = MaterialRegistry()


__all__ = [
    "CallableIndex",
    "ConstantIndex",
    "DEFAULT_MATERIALS",
    "FusedSilica",
    "MaterialRegistry",
    "RefractiveIndexModel",
]
