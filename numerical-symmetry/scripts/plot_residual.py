## { SCRIPT

##
## === DEPENDENCIES
##

## stdlib
from pathlib import Path

## third-party
import numpy

from numpy.typing import NDArray

## personal
from jormi.ww_arrays.mask_2d_arrays import DiagonalMasks2D
from jormi.ww_io import manage_io
from jormi.ww_plots import (
    add_color,
    manage_plots,
    plot_data,
    style_plots,
)
from jormi.ww_types import box_positions

##
## === CONSTANTS
##

## inputs and outputs
ROOT_DIR: Path = Path(__file__).parents[1]
DATASET_PATH: Path = ROOT_DIR / "datasets/orszag_tang-ncells=1024-unsymmetric.npz"
FIGURE_TAG: str = "residual"
FIGURE_PATH: Path = ROOT_DIR / f"figures/{DATASET_PATH.stem}-{FIGURE_TAG}.png"

## plotting details
AXIS_BOUNDS: plot_data.AxisBounds = ((-0.5, 0.5), (-0.5, 0.5))

CURRENT_DENSITY_PALETTE_NAME = "cmr.gothic_r"
CURRENT_DENSITY_PALETTE_RANGE: tuple[float, float] = (0.0, 1.0)
CURRENT_DENSITY_CBAR_BOUNDS: tuple[float, float] = (-2.0, 0.0)
CURRENT_DENSITY_LABEL: str = r"$\log_{10}\left(\Delta x \left| \nabla \times \vec{b} \right|\right)$"

RESIDUAL_PALETTE_NAME = "cmr.prinsenvlag"
RESIDUAL_PALETTE_RANGE: tuple[float, float] = (0.0, 1.0)
RESIDUAL_CLIP_PERCENTILE: float = 99.0
RESIDUAL_LABEL: str = r"$\left| \nabla \times \vec{b} \right| - R_{180^\circ}\left(\left| \nabla \times \vec{b} \right|\right)$"

##
## === HELPER FUNCTIONS
##


def load_slice_view(
    *,
    dataset_path: Path,
) -> tuple[NDArray[numpy.floating], float]:
    """Load the current-density slice indexed [row, col] for plotting, with the simulation cell width."""
    with numpy.load(dataset_path) as npz_file:
        j_magn_sarray = npz_file["sarray_2d"]
        cell_width = float(npz_file["cell_width"])
    slice_view = plot_data.as_plot_view(
        data_array=j_magn_sarray,
        data_format="xy",
    )
    return slice_view, cell_width


def compute_log10_scaled_slice(
    *,
    j_magn_sarray: NDArray[numpy.floating],
    cell_width: float,
) -> NDArray[numpy.floating]:
    """Scale the current density by the cell width, then take its base-10 logarithm."""
    return numpy.log10(cell_width * j_magn_sarray)


def compute_rot180_residual(
    *,
    j_magn_sarray: NDArray[numpy.floating],
) -> NDArray[numpy.floating]:
    """Compute the departure from point-reflection symmetry; zero everywhere for a symmetric field."""
    return j_magn_sarray - j_magn_sarray[::-1, ::-1]


def compute_symmetric_cbar_bounds(
    *,
    residual_sarray: NDArray[numpy.floating],
    clip_percentile: float,
) -> tuple[float, float]:
    """Compute colorbar bounds centred on zero, clipped at a percentile of the residual magnitude."""
    clip_value = float(
        numpy.percentile(
            numpy.abs(residual_sarray),
            clip_percentile,
        ),
    )
    if clip_value == 0.0:
        clip_value = float(numpy.finfo(residual_sarray.dtype).eps)
    return (-clip_value, clip_value)


def mask_slice(
    *,
    sarray: NDArray[numpy.floating],
    mask: NDArray[numpy.bool],
) -> NDArray[numpy.floating]:
    """Blank out every cell outside `mask`, so the masked region renders transparent."""
    return numpy.where(mask, sarray, numpy.nan)


def draw_masked_layer(
    *,
    ax: manage_plots.PlotAxis,
    sarray: NDArray[numpy.floating],
    mask: NDArray[numpy.bool],
    cbar_bounds: tuple[float, float],
    palette_config: add_color.PaletteConfig,
    cbar_label: str,
    cbar_side: box_positions.Positions.PositionLike,
) -> None:
    """Draw one masked triangle of the panel, with its own colorbar on the given side."""
    plot_data.plot_2d_array(
        ax=ax,
        array_2d=mask_slice(
            sarray=sarray,
            mask=mask,
        ),
        data_format="ij",
        axis_bounds=AXIS_BOUNDS,
        cbar_bounds=cbar_bounds,
        palette_config=palette_config,
        add_cbar=False,
    )
    add_color.add_colorbar(
        ax=ax,
        palette=add_color.make_palette(
            config=palette_config,
            value_range=cbar_bounds,
        ),
        label=cbar_label,
        cbar_side=cbar_side,
        label_size=19.0,
        label_pad=25.0,
    )


def plot_split_panel(
    *,
    ax: manage_plots.PlotAxis,
    log10_j_magn_sarray: NDArray[numpy.floating],
    residual_sarray: NDArray[numpy.floating],
) -> None:
    """Draw the current density in the upper-left triangle and its rot180 residual in the lower-right."""
    num_rows, num_cols = log10_j_magn_sarray.shape
    draw_masked_layer(
        ax=ax,
        sarray=log10_j_magn_sarray,
        mask=DiagonalMasks2D.get_mask_below_main_diagonal(
            num_rows=num_rows,
            num_cols=num_cols,
        ),
        cbar_bounds=CURRENT_DENSITY_CBAR_BOUNDS,
        palette_config=add_color.SequentialConfig(
            palette_name=CURRENT_DENSITY_PALETTE_NAME,
            palette_range=CURRENT_DENSITY_PALETTE_RANGE,
        ),
        cbar_label=CURRENT_DENSITY_LABEL,
        cbar_side=box_positions.Positions.Side.Left,
    )
    draw_masked_layer(
        ax=ax,
        sarray=residual_sarray,
        mask=DiagonalMasks2D.get_mask_above_main_diagonal(
            num_rows=num_rows,
            num_cols=num_cols,
        ),
        cbar_bounds=compute_symmetric_cbar_bounds(
            residual_sarray=residual_sarray,
            clip_percentile=RESIDUAL_CLIP_PERCENTILE,
        ),
        palette_config=add_color.DivergingConfig(
            mid_value=0.0,
            palette_name=RESIDUAL_PALETTE_NAME,
            palette_range=RESIDUAL_PALETTE_RANGE,
        ),
        cbar_label=RESIDUAL_LABEL,
        cbar_side=box_positions.Positions.Side.Right,
    )
    ax.plot(
        [
            AXIS_BOUNDS[0][0],
            AXIS_BOUNDS[0][1],
        ],
        [
            AXIS_BOUNDS[1][0],
            AXIS_BOUNDS[1][1],
        ],
        color="black",
        linestyle=":",
        linewidth=0.75,
    )
    ax.set_xticks([])
    ax.set_yticks([])


##
## === PROGRAM MAIN
##


def main() -> None:
    style_plots.set_theme()
    manage_io.create_directory(
        directory=FIGURE_PATH.parent,
        verbose=False,
    )
    j_magn_sarray, cell_width = load_slice_view(dataset_path=DATASET_PATH)
    log10_j_magn_sarray = compute_log10_scaled_slice(
        j_magn_sarray=j_magn_sarray,
        cell_width=cell_width,
    )
    residual_sarray = compute_rot180_residual(j_magn_sarray=j_magn_sarray)
    fig, ax = manage_plots.create_figure(axis_shape=(5, 5), fig_scale=1.1)
    plot_split_panel(
        ax=ax,
        log10_j_magn_sarray=log10_j_magn_sarray,
        residual_sarray=residual_sarray,
    )
    manage_plots.save_figure(
        fig=fig,
        fig_path=FIGURE_PATH,
    )


##
## === ENTRY POINT
##

if __name__ == "__main__":
    main()

## } SCRIPT
