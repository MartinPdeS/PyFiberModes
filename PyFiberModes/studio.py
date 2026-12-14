"""Desktop exploration of circular fibers with reproducible JSON sessions."""

from dataclasses import dataclass, asdict
import json
from pathlib import Path
import numpy as np
from PyFiberModes.directories import PACKAGE_PATH
from PyFiberModes.experiment import Experiment
from PyFiberModes.fiber import Fiber, load_fiber
from PyFiberModes.mode import Mode
from PyFiberModes.optimization import DesignParameter, ModalTarget, fit_modes
from PyFiberModes.propagation import CoupledModeSystem
from PyFiberModes.sensitivity import dispersion_components
from PyFiberModes.units import Length, Quantity, ureg, in_units


@dataclass(kw_only=True)
class Session:
    """Studio inputs with explicit wavelength, layer radius and coupling units.

    The optional layer table contains radius and index pairs from the center
    outwards. The final layer extends to infinity. A string index denotes a
    PyOptik material identifier from a local catalog snapshot.
    """

    wavelength: Length
    catalog: str | None = None
    family: str = "LP"
    order: int = 0
    radial: int = 1
    layers: list | None = None
    view: str = "Field"
    component: str = "Ex"
    target_index: float | None = None
    coupling: Quantity | None = None
    propagation_length: Length | None = None

    def __post_init__(self):
        """Check dimensional inputs before a simulation or export."""
        in_units(value=self.wavelength, unit="meter", name="wavelength", shape=(), positive=True)
        if bool(self.catalog) == bool(self.layers):
            raise ValueError("specify either a fiber catalog name or a layer table")
        if self.view == "Propagation" and self.coupling is None:
            raise ValueError("Propagation requires coupling")
        if self.view == "Propagation" and self.propagation_length is None:
            raise ValueError("Propagation requires propagation_length")
        if self.propagation_length is not None:
            in_units(value=self.propagation_length, unit="meter", name="propagation_length", shape=(), positive=True)
        if self.coupling is not None:
            in_units(value=self.coupling, unit="1/meter", name="coupling", shape=())
        if self.view == "Optimize" and self.target_index is None:
            raise ValueError("Optimize requires target_index")
        if self.target_index is not None and not (self.target_index > 0 and np.isfinite(self.target_index)):
            raise ValueError("target_index must be positive and finite")
        for number, (radius, _) in enumerate(self.layers or []):
            if radius is None and number == len(self.layers) - 1:
                continue
            in_units(value=radius, unit="meter", name="radius", shape=(), positive=True)

    @classmethod
    def from_dict(cls, *, data):
        """Read a Studio file or form using its fixed display units.

        Parameters
        ----------
        data : dict
            Wavelength in nm, interface radii in µm, coupling in inverse meters
            and propagation length in mm.

        Returns
        -------
        Session
            Validated model with quantity-valued lengths and coupling.
        """
        values = dict(data)
        if values.get("wavelength_nm") is None:
            raise ValueError("wavelength_nm is required")
        values["wavelength"] = values.pop("wavelength_nm") * ureg.nm
        distance = values.pop("propagation_length_mm", None)
        if distance is not None:
            values["propagation_length"] = distance * ureg.mm
        coupling = values.pop("coupling_per_m", None)
        if coupling is not None:
            values["coupling"] = coupling / ureg.m
        if values.get("layers"):
            values["layers"] = [
                (None if radius is None else radius * ureg.um, index)
                for radius, index in values["layers"]
            ]
        return cls(**values)

    def to_dict(self):
        """Serialize the model in Studio display units.

        Returns
        -------
        dict
            JSON-compatible values in nm, µm, inverse meters and mm.
        """
        values = asdict(self)
        values["wavelength_nm"] = float(values.pop("wavelength").m_as("nm"))
        distance = values.pop("propagation_length")
        if distance is not None:
            values["propagation_length_mm"] = float(distance.m_as("mm"))
        coupling = values.pop("coupling")
        if coupling is not None:
            values["coupling_per_m"] = float(coupling.m_as("1/meter"))
        if self.layers:
            values["layers"] = [
                [None if radius is None else float(radius.m_as("um")), index]
                for radius, index in self.layers
            ]
        return values

    def build(self, *, wavelength: Length):
        """Create a fresh unit-aware fiber at a vacuum wavelength."""
        if not self.layers:
            return load_fiber(fiber_name=self.catalog, wavelength=wavelength)
        if len(self.layers) < 2:
            raise ValueError("include the exterior layer")
        fiber = Fiber(wavelength=wavelength)
        previous_radius = 0.0
        for number, (radius, index) in enumerate(self.layers):
            if isinstance(index, str):
                from PyOptik import MaterialCatalog

                model = MaterialCatalog.from_snapshot().get(index).load()
                value = model.compute_refractive_index(wavelength=wavelength)
                index = np.asarray(
                    value.to("dimensionless").magnitude if hasattr(value, "to") else value
                ).item()
                if np.imag(index):
                    raise ValueError("Studio requires lossless materials")
                index = np.real(index)
            radius = np.inf if number == len(self.layers) - 1 else float(radius.m_as("um"))
            if radius <= previous_radius or (number < len(self.layers) - 1 and not np.isfinite(radius)):
                raise ValueError("interface radii must be finite, positive and increasing")
            previous_radius = radius
            fiber.add_layer(name=f"layer_{number}", radius=radius * ureg.um, index=index * ureg.dimensionless)
        fiber.initialize_layers()
        return fiber

    def export(self, *, path):
        """Save the JSON model and a matching runnable Python script."""
        path = Path(path).with_suffix(".json")
        path.write_text(json.dumps(self.to_dict(), indent=2, allow_nan=False))
        path.with_suffix(".py").write_text(
            "from PyFiberModes.studio import Session\nimport matplotlib.pyplot as plt\n"
            f"session = Session.from_dict(data={self.to_dict()!r})\n"
            "session.draw(figure=plt.figure(layout='constrained'))\nplt.show()\n"
        )

    def draw(self, *, figure):
        """Evaluate the chosen analysis and populate a Matplotlib figure."""
        wave = self.wavelength.to("nm")
        fiber = self.build(wavelength=wave)
        mode = Mode(family=self.family, nu=self.order, m=self.radial)
        figure.clear()
        axis = figure.subplots()
        if self.view == "Modes":
            modes = fiber.find_modes(families=("LP", "HE", "EH", "TE", "TM"), max_nu=2, max_m=2)
            axis.scatter(
                [str(item) for item in modes], [fiber.get_effective_index(mode=item).magnitude for item in modes]
            )
            axis.set(ylabel="Effective index", title="Guided modes through order 2")
            axis.tick_params(axis="x", rotation=45)
        elif self.view == "Field":
            fiber.solve(mode=mode).unwrap()
            limit = fiber.first_layer.radius_out * 3
            field = fiber.get_mode_field(mode=mode, limit=limit, n_point=161)
            values = field.get_components(components=[self.component])[self.component]
            size = limit.to("um").magnitude
            image = axis.imshow(
                values.magnitude.real, extent=(-size, size, -size, size), origin="lower", cmap="RdBu_r"
            )
            figure.colorbar(image, ax=axis, label=str(values.units))
            axis.set(xlabel="x (µm)", ylabel="y (µm)", title=f"{mode}  ·  {self.component}")
        elif self.view == "Taper":
            scales = np.linspace(1, 0.5, 31)
            data = Experiment(
                fiber=fiber,
                wavelength=wave,
                radius_scale=scales,
                modes=[mode],
                axis="radius_scale",
                tracking="overlap",
            ).compute()
            axis.plot(scales, data["effective_index"].magnitude[:, 0, 0])
            axis.set(xlabel="Radius scale", ylabel="Effective index", title=str(mode))
        elif self.view == "Dispersion":
            waves = np.linspace(0.92, 1.08, 13) * wave
            data = [dispersion_components(fiber=lambda wave: self.build(wavelength=wave), wavelength=value, mode=mode) for value in waves]
            for key in ("total", "material", "waveguide"):
                axis.plot(waves.magnitude, [point[key].magnitude for point in data], label=key)
            axis.set(xlabel="Wavelength (nm)", ylabel="Dispersion (ps / nm / km)", title=str(mode))
            axis.legend()
        elif self.view == "Propagation":
            # Two identical phase-matched copies of the chosen mode.
            beta = fiber.solve(mode=mode).unwrap().magnitude * 2 * np.pi / fiber.wavelength
            coupling = np.array([[0, 1], [1, 0]]) * self.coupling
            system = CoupledModeSystem(betas=np.ones(2) * beta, coupling=coupling)
            positions = np.linspace(0, 1, 201) * self.propagation_length.to("mm")
            result = system.propagate(initial=[1, 0], z=positions)
            axis.plot(positions.magnitude, result.powers.magnitude)
            axis.set(
                xlabel="Distance (mm)", ylabel="Power fraction", title=f"Phase-matched pair of {mode} modes"
            )
            axis.legend(["Input", "Coupled"])
        elif self.view == "Optimize":
            radius = fiber.first_layer.radius_out
            target = ModalTarget(
                mode=mode,
                metric="effective_index",
                value=self.target_index * ureg.dimensionless,
                tolerance=1e-6 * ureg.dimensionless,
            )
            fit = fit_modes(
                fiber=fiber,
                parameters=[DesignParameter.layer_radius(layer=0, bounds=(0.8 * radius, 1.2 * radius))],
                targets=[target],
                method="Nelder-Mead",
                options={"xatol": 1e-12},
            )
            if not fit.success:
                raise RuntimeError(fit.message)
            radii = np.linspace(0, 2, 151) * radius
            for profile, label in ((fiber, "Initial"), (fit.fiber, "Optimized")):
                axis.plot(radii.to("um").magnitude, profile.get_index_profile(radius=radii).magnitude, label=label)
            axis.set(
                xlabel="Radius (µm)",
                ylabel="Index",
                title=f"Best effective index {fit.fiber.get_effective_index(mode=mode).magnitude:.7f}",
            )
            axis.legend()
        else:
            raise ValueError("unknown view")
        return figure


def main():
    """Launch the optional Tk and Matplotlib desktop application."""
    import tkinter as tk
    from tkinter import ttk, filedialog, messagebox
    from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg, NavigationToolbar2Tk
    from matplotlib.figure import Figure

    root = tk.Tk()
    root.title("PyFiberModes Studio")
    panel = ttk.Frame(root, padding=18)
    panel.pack(side="left", fill="y")
    figure = Figure(figsize=(7, 5), layout="constrained")
    canvas = FigureCanvasTkAgg(figure, master=root)
    canvas.get_tk_widget().pack(fill="both", expand=True)
    NavigationToolbar2Tk(canvas, root)
    controls = {}
    catalog = sorted(path.stem for path in (PACKAGE_PATH / "fiber_files").glob("*.yaml"))
    choices = {
        "catalog": ["", *catalog],
        "family": ["LP", "HE", "EH", "TE", "TM"],
        "view": ["Field", "Modes", "Taper", "Dispersion", "Propagation", "Optimize"],
        "component": ["Ex", "Ey", "Ez", "Hx", "Hy", "Hz"],
    }
    defaults = {
        "catalog": "", "wavelength_nm": "", "family": "LP", "order": 0, "radial": 1,
        "layers": "[]", "view": "Field", "component": "Ex", "target_index": "", "coupling_per_m": "",
        "propagation_length_mm": "",
    }
    ttk.Label(panel, text="Fiber and mode", font=("Helvetica", 16, "bold")).pack(anchor="w")
    for key, value in defaults.items():
        ttk.Label(panel, text=key.replace("_", " ").capitalize()).pack(anchor="w", pady=(7, 1))
        variable = tk.StringVar(value=str(value))
        controls[key] = variable
        if key in choices:
            ttk.Combobox(panel, textvariable=variable, values=choices[key], state="readonly").pack(fill="x")
        else:
            ttk.Entry(panel, textvariable=variable, width=32).pack(fill="x")
        if key == "layers":
            ttk.Label(panel, text="Optional [radius µm, index] rows\n[[4.1, 1.45], [null, 1.444]]").pack(
                anchor="w"
            )

    def run(*, export=False):
        """Read inputs and dispatch a simulation or export."""
        try:
            inputs = {}
            for key, control in controls.items():
                text = control.get().strip()
                if not text:
                    continue
                if key == "layers":
                    inputs[key] = json.loads(text)
                elif key in ("wavelength_nm", "target_index", "coupling_per_m", "propagation_length_mm"):
                    inputs[key] = float(text)
                else:
                    inputs[key] = type(defaults[key])(text)
            session = Session.from_dict(data=inputs)
            if export:
                path = filedialog.asksaveasfilename(defaultextension=".json")
                if path:
                    session.export(path=path)
            else:
                session.draw(figure=figure)
                canvas.draw_idle()
        except (ValueError, TypeError, RuntimeError, ImportError, LookupError, OSError) as error:
            messagebox.showerror("Simulation", str(error))

    ttk.Button(panel, text="Calculate", command=run).pack(fill="x", pady=12)
    ttk.Button(panel, text="Save JSON and Python", command=lambda: run(export=True)).pack(fill="x")
    root.mainloop()


if __name__ == "__main__":
    main()
