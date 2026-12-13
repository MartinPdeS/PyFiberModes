"""Optional Matplotlib visualizations for fiber-mode results."""
from typing import TYPE_CHECKING

import numpy as np

if TYPE_CHECKING:
    from matplotlib.figure import Figure

    from PyFiberModes.field import Field


def plot_field(
    *,
    field: "Field",
    plot_type: list[str] | tuple[str, ...] = (),
    show: bool = True,
    save_filename: str | None = None,
    representation="auto", show_interfaces=False,
) -> "Figure":
    """Plot selected components of a computed modal field.

    Parameters
    ----------
    field : Field
        Modal field whose components will be rendered.
    plot_type : list of str or tuple of str, optional
        Names of the field components to plot.
    show : bool, optional
        Display the figure interactively after rendering.
    save_filename : str, optional
        Destination at which to save the rendered figure.
    representation : str
        One of auto, real, imaginary, magnitude, phase.
    show_interfaces : bool
        Draw circular material interfaces.

    Returns
    -------
    matplotlib.figure.Figure
        Figure containing one axis per requested component.

    Raises
    ------
    ImportError
        If Matplotlib is not installed.
    ValueError
        If no field components are requested.
    """
    try:
        import matplotlib.pyplot as plt
        from matplotlib.colors import LinearSegmentedColormap
    except ImportError as error:
        raise ImportError(
            "Field plotting requires the optional plotting dependencies. "
            "Install them with `python -m pip install 'PyFiberModes[plotting]'`."
        ) from error

    if not plot_type:
        raise ValueError("plot_type must contain at least one field component")

    color_map = LinearSegmentedColormap.from_list(
        "blue_black_red",
        ("#2455a4", "#000000", "#d73027"),
    )
    transforms = {"real": np.real, "imaginary": np.imag, "magnitude": np.abs, "phase": np.angle}
    if representation not in (*transforms, "auto"):
        raise ValueError("invalid field representation")
    components = field.get_components(components=plot_type)
    columns = min(3, len(components))
    rows = (len(components)+columns-1)//columns
    figure, axes = plt.subplots(rows, columns, squeeze=False, figsize=(4.4*columns,4*rows), layout="constrained")
    extent = field.limit.to("micrometer").magnitude
    for axis, (name, component) in zip(axes.flat, components.items()):
        component = component.magnitude
        selected = representation
        if selected == "auto":
            selected = "magnitude" if np.iscomplexobj(component) else "real"
        values = transforms[selected](component)
        maximum = np.pi if selected == "phase" else float(np.max(np.abs(values))) or 1
        palette = {"phase":"twilight", "magnitude":"viridis"}.get(selected, color_map)
        image = axis.imshow(values, origin="lower", extent=(-extent,extent,-extent,extent),
                            vmin=0 if selected=="magnitude" else -maximum, vmax=maximum, cmap=palette)
        if show_interfaces:
            for layer in field.fiber.layers[:-1]:
                axis.add_patch(plt.Circle((0,0),layer.radius_out.to("micrometer").magnitude,fill=False,color="white",lw=.8,ls="--"))
        axis.set(xlabel="x (µm)",ylabel="y (µm)",title=name)
        figure.colorbar(image,ax=axis,shrink=.75,label="rad" if selected=="phase" else ("V/m" if name.startswith("E") else "A/m"))
    for axis in list(axes.flat)[len(components):]:
        axis.remove()
    if save_filename:
        figure.savefig(save_filename)
    if show:
        plt.show()
    return figure
