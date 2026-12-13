"""Factories for constructing parameterized multilayer fibers."""

from itertools import product
from dataclasses import dataclass
import numpy as np
from PyFiberModes.fiber import Fiber
from PyFiberModes.units import Length, RefractiveIndex, in_units


@dataclass(kw_only=True)
class ProxyLayer:
    """
    Represents a layer configuration in a fiber, with name, radius, and refractive index.

    Parameters
    ----------
    name : str
        Name of the layer.
    radius : pint.Quantity
        Radius values for the layer (in meters).
    index : pint.Quantity
        Refractive index values for the layer.
    """
    name: str
    radius: Length
    index: RefractiveIndex

    def __post_init__(self):
        """Normalize scalar layer parameters into one-dimensional arrays."""
        self.name = [self.name]
        radius = in_units(value=self.radius, unit="meter", name="radius", positive=True, finite=False)
        if np.isnan(radius.magnitude).any():
            raise ValueError("radius cannot be NaN")
        self.radius = np.atleast_1d(radius)
        self.index = np.atleast_1d(in_units(value=self.index, unit="dimensionless", name="index", positive=True))

    def get_generator(self):
        """
        Create a generator for all combinations of name, radius, and index.

        Returns
        -------
        generator : itertools.product
            Generator yielding tuples of (name, radius, index).
        """
        return product(self.name, self.radius, self.index)


class FiberFactory:
    """
    Factory to create and manage multiple Fiber instances with various configurations.

    Parameters
    ----------
    wavelength : TypedUnit.Length
        Wavelength (in meters) used for fiber simulations.

    Attributes
    ----------
    layers_list : list[ProxyLayer]
        List of ProxyLayer objects representing the layers of the fiber.
    wavelength : TypedUnit.Length
        Wavelength used in simulations.
    """

    def __init__(self, *, wavelength: Length):
        """Initialize an empty fiber-configuration factory.

        Parameters
        ----------
        wavelength : TypedUnit.Length
            Vacuum wavelength in meters for generated fibers.
        """
        self.layers_list = []
        self.wavelength = wavelength

    @property
    def wavelength(self) -> Length:
        """Vacuum wavelength used when constructing each fiber."""
        return self._wavelength

    @wavelength.setter
    def wavelength(self, value: Length):
        """Validate new wavelengths before replacing the current value."""
        self._wavelength = in_units(value=value, unit="meter", name="wavelength", shape=(), positive=True)

    def add_layer(self, *, index: RefractiveIndex, name: str, radius: Length):
        """
        Add a new layer to the fiber factory.

        Parameters
        ----------
        index : TypedUnit.RefractiveIndex
            Refractive index of the layer.
        name : str
            Name of the layer.
        radius : TypedUnit.Length
            Outer radius. Use an infinite length for an unbounded exterior.
        """
        layer = ProxyLayer(name=name, radius=radius, index=index)
        self.layers_list.append(layer)

    def get_overall_generator(self):
        """
        Generate all possible combinations of layer configurations.

        Returns
        -------
        overall_generator : itertools.product
            Generator yielding all possible layer configurations.
        """
        generators = [layer.get_generator() for layer in self.layers_list]
        return product(*generators)

    def __getitem__(self, index: int) -> Fiber:
        """
        Retrieve a specific fiber configuration by index.

        Parameters
        ----------
        index : int
            Index of the desired fiber configuration.

        Returns
        -------
        fiber : Fiber
            A Fiber object with the selected configuration.
        """
        structure = list(self.get_overall_generator())[index]
        fiber = self._create_fiber_from_structure(structure)
        return fiber

    def __iter__(self):
        """
        Iterate through all possible fiber configurations.

        Yields
        ------
        fiber : Fiber
            A Fiber object with the next configuration in the sequence.
        """
        for structure in self.get_overall_generator():
            yield self._create_fiber_from_structure(structure)

    def _create_fiber_from_structure(self, structure) -> Fiber:
        """
        Create a Fiber object from a given structure.

        Parameters
        ----------
        structure : iterable
            An iterable containing tuples of (name, radius, index) for each layer.

        Returns
        -------
        fiber : Fiber
            A Fiber object initialized with the given structure.
        """
        fiber = Fiber(wavelength=self.wavelength)
        for name, radius, index in structure:
            fiber.add_layer(name=name, radius=radius, index=index)
        fiber.initialize_layers()
        return fiber
