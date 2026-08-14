## { SCRIPT

##
## === DEPENDENCIES
##

## stdlib
from dataclasses import dataclass, field
from pathlib import Path

## third-party
import numpy

from matplotlib import gridspec as mpl_gridspec
from matplotlib import patches as mpl_patches
from matplotlib import pyplot as mpl_plot
from matplotlib.figure import Figure as mpl_Figure
from matplotlib.ticker import (
    AutoMinorLocator,
    FuncFormatter,
    MultipleLocator,
)
from numpy.typing import NDArray

## personal
from jormi.ww_arrays import compute_array_stats
from jormi.ww_arrays.mask_2d_arrays import DiagonalMasks2D
from jormi.ww_io import manage_io, manage_log
from jormi.ww_plots import (
    add_color,
    manage_plots,
    plot_data,
    style_plots,
)
from jormi.ww_validation import validate_types

##
## === DATA STRUCTURES
##


@dataclass(frozen=True)
class BoundedSlice:
    sarray_2d: NDArray[numpy.floating]
    axis_bounds: plot_data.AxisBounds


@dataclass(frozen=True)
class ZoomRegion:
    """A square zoom-in region: `width` gives both the x- and y-extent, from `x_lo`/`y_lo`."""

    x_lo: float
    y_lo: float
    width: float

    def __post_init__(
        self,
    ) -> None:
        validate_types.ensure_finite_float(
            param=self.width,
            param_name="width",
            require_positive=True,
            allow_zero=False,
        )

    @property
    def x_hi(
        self,
    ) -> float:
        return self.x_lo + self.width

    @property
    def y_hi(
        self,
    ) -> float:
        return self.y_lo + self.width


@dataclass
class FigureGrid:
    num_rows: int
    num_cols: int
    fig_size: tuple[float, float]
    fig: mpl_Figure = field(init=False)
    grid_spec: mpl_gridspec.GridSpec = field(init=False)
    claimed: NDArray[numpy.bool_] = field(init=False)

    def __post_init__(
        self,
    ) -> None:
        self.fig = mpl_plot.figure(figsize=self.fig_size)
        self.grid_spec = mpl_gridspec.GridSpec(
            nrows=self.num_rows,
            ncols=self.num_cols,
            figure=self.fig,
            left=0.0,
            right=1.0,
            bottom=0.0,
            top=1.0,
            wspace=0.01,
            hspace=0.01,
        )
        self.claimed = numpy.zeros((self.num_rows, self.num_cols), dtype=numpy.bool_)

    def plot(
        self,
        *,
        row_slice: slice,
        col_slice: slice,
        bounded_slice: BoundedSlice | None = None,
        add_cbar: bool = False,
    ) -> manage_plots.PlotAxis:
        """
        Reserve `row_slice`, `col_slice` for a new axis, and plot `bounded_slice` onto it.

        Passing no `bounded_slice` reserves a bare axis, for callers that draw onto it themselves.
        Raises `ValueError` if any cell in that zoom_region has already been claimed by a prior call.
        """
        if self.claimed[row_slice, col_slice].any():
            raise ValueError(f"grid zoom_region rows={row_slice}, cols={col_slice} is already claimed.")
        self.claimed[row_slice, col_slice] = True
        ax = self.fig.add_subplot(self.grid_spec[row_slice, col_slice])
        if bounded_slice is not None:
            plot_sarray_2d(
                ax=ax,
                bounded_slice=bounded_slice,
                add_cbar=add_cbar,
            )
        return ax


##
## === CONSTANTS
##

## inputs and outputs
ROOT_DIR: Path = Path(__file__).parents[1]
DATASET_PATH: Path = ROOT_DIR / "datasets/orszag_tang-ncells=8192-symmetric.npz"
FIGURE_TAG: str = "zoomins"
FIGURE_PATH: Path = ROOT_DIR / f"figures/{DATASET_PATH.stem}-{FIGURE_TAG}.png"

## zoom-in regions, drawn top to bottom down the right-hand column
ZOOM_REGIONS: tuple[ZoomRegion, ...] = (
    ZoomRegion(
        x_lo=0.05,
        y_lo=-0.075,
        width=0.08,
    ),
    ZoomRegion(
        x_lo=0.275,
        y_lo=-0.25,
        width=0.15,
    ),
)

## plotting details
AXIS_BOUNDS: plot_data.AxisBounds = ((-0.5, 0.5), (-0.5, 0.5))
SHOW_TICK_LABELS: bool = False
MAIN_MAJOR_TICK_STEP: float = 0.25
MAIN_MINOR_TICK_STEP: float = 0.05
MAIN_LABELED_TICK_VALUES_X: tuple[float, ...] = (-0.5, -0.25, 0, 0.25)
MAIN_LABELED_TICK_VALUES_Y: tuple[float, ...] = (-0.5, -0.25, 0, 0.25, 0.5)

CBAR_THICKNESS: float = 0.055
CURRENT_DENSITY_PALETTE_NAME: str = "cmr.gothic_r"
CURRENT_DENSITY_PALETTE_RANGE: tuple[float, float] = (0.0, 1.0)
CURRENT_DENSITY_CBAR_BOUNDS: tuple[float, float] = (-3.1, -0.5)
CURRENT_DENSITY_LABEL: str = r"$\log_{10} \left( \Delta x \, |\nabla \times \vec{b}| \right)$"

RESIDUAL_PALETTE_NAME: str = "cmr.prinsenvlag"
RESIDUAL_PALETTE_RANGE: tuple[float, float] = (0.0, 1.0)
RESIDUAL_CBAR_BOUNDS: tuple[float, float] = (-1.1e-6, 1.1e-6)
RESIDUAL_LABEL: str = r"$\left| \nabla \times \vec{b} \right| - R_{180^\circ}\left(\left| \nabla \times \vec{b} \right|\right)$"

##
## === HELPER FUNCTIONS
##


def load_bounded_slices(
    *,
    dataset_path: Path,
) -> tuple[BoundedSlice, BoundedSlice]:
    """Load the full-domain slice as (log10 cell-width-scaled current density, rot180 residual)."""
    with numpy.load(dataset_path) as npz_file:
        j_magn_sarray = npz_file["sarray_2d"]
        cell_width = float(npz_file["cell_width"])
    log10_slice = BoundedSlice(
        sarray_2d=compute_array_stats.compute_safe_log10(cell_width * numpy.abs(j_magn_sarray)),
        axis_bounds=AXIS_BOUNDS,
    )
    residual_slice = BoundedSlice(
        sarray_2d=j_magn_sarray - j_magn_sarray[::-1, ::-1],
        axis_bounds=AXIS_BOUNDS,
    )
    return log10_slice, residual_slice


def mask_slice(
    *,
    sarray: NDArray[numpy.floating],
    mask: NDArray[numpy.bool],
) -> NDArray[numpy.floating]:
    """Blank out every cell outside `mask`, so the masked region renders transparent."""
    return numpy.where(mask, sarray, numpy.nan)


def crop_to_region(
    *,
    bounded_slice: BoundedSlice,
    zoom_region: ZoomRegion,
) -> BoundedSlice:
    """Cut `zoom_region` out of the slice, carrying its own axis bounds."""
    num_cells_x, num_cells_y = bounded_slice.sarray_2d.shape
    domain_x_lo, domain_x_hi = bounded_slice.axis_bounds[0]
    domain_y_lo, domain_y_hi = bounded_slice.axis_bounds[1]
    index_x_lo = round((zoom_region.x_lo - domain_x_lo) / (domain_x_hi - domain_x_lo) * num_cells_x)
    index_x_hi = round((zoom_region.x_hi - domain_x_lo) / (domain_x_hi - domain_x_lo) * num_cells_x)
    index_y_lo = round((zoom_region.y_lo - domain_y_lo) / (domain_y_hi - domain_y_lo) * num_cells_y)
    index_y_hi = round((zoom_region.y_hi - domain_y_lo) / (domain_y_hi - domain_y_lo) * num_cells_y)
    return BoundedSlice(
        sarray_2d=bounded_slice.sarray_2d[index_x_lo:index_x_hi, index_y_lo:index_y_hi],
        axis_bounds=((zoom_region.x_lo, zoom_region.x_hi), (zoom_region.y_lo, zoom_region.y_hi)),
    )


def overlay_zoomin_box(
    *,
    ax: manage_plots.PlotAxis,
    bounds: plot_data.AxisBounds,
) -> None:
    (x_lo, x_hi), (y_lo, y_hi) = bounds
    ax.add_patch(
        mpl_patches.Rectangle(
            (x_lo, y_lo),
            x_hi - x_lo,
            y_hi - y_lo,
            fill=False,
            edgecolor="black",
            linewidth=1.0,
        ),
    )


def plot_sarray_2d(
    *,
    ax: manage_plots.PlotAxis,
    bounded_slice: BoundedSlice,
    add_cbar: bool,
) -> None:
    palette_config = add_color.SequentialConfig(
        palette_name=CURRENT_DENSITY_PALETTE_NAME,
        palette_range=CURRENT_DENSITY_PALETTE_RANGE,
    )
    ## early-time slices (e.g. t=0) sit entirely below `cbar_bounds`, before any current sheets have
    ## formed; clip rather than let `plot_2d_array` reject the out-of-range array outright
    clipped_sarray_2d = numpy.clip(
        bounded_slice.sarray_2d,
        CURRENT_DENSITY_CBAR_BOUNDS[0],
        CURRENT_DENSITY_CBAR_BOUNDS[1],
    )
    plot_data.plot_2d_array(
        ax=ax,
        array_2d=clipped_sarray_2d,
        data_format="xy",
        axis_bounds=bounded_slice.axis_bounds,
        cbar_bounds=CURRENT_DENSITY_CBAR_BOUNDS,
        palette_config=palette_config,
        add_cbar=False,
    )
    if add_cbar:
        add_color.add_colorbar(
            ax=ax,
            palette=add_color.make_palette(
                config=palette_config,
                value_range=CURRENT_DENSITY_CBAR_BOUNDS,
            ),
            label=CURRENT_DENSITY_LABEL,
            cbar_side="top",
            cbar_thickness=CBAR_THICKNESS,
            label_size=24,
            label_pad=18.0,
        )


def plot_split_main_panel(
    *,
    ax: manage_plots.PlotAxis,
    log10_slice: BoundedSlice,
    residual_slice: BoundedSlice,
) -> None:
    """Draw the rot180 residual in the upper-left triangle and the current density in the lower-right."""
    num_cells_x, num_cells_y = log10_slice.sarray_2d.shape
    residual_mask = DiagonalMasks2D.get_mask_above_main_diagonal(
        num_rows=num_cells_x,
        num_cols=num_cells_y,
    )
    current_density_mask = DiagonalMasks2D.get_mask_below_main_diagonal(
        num_rows=num_cells_x,
        num_cols=num_cells_y,
    )
    residual_palette_config = add_color.DivergingConfig(
        mid_value=0.0,
        palette_name=RESIDUAL_PALETTE_NAME,
        palette_range=RESIDUAL_PALETTE_RANGE,
    )
    current_density_palette_config = add_color.SequentialConfig(
        palette_name=CURRENT_DENSITY_PALETTE_NAME,
        palette_range=CURRENT_DENSITY_PALETTE_RANGE,
    )
    plot_data.plot_2d_array(
        ax=ax,
        array_2d=mask_slice(
            sarray=numpy.clip(residual_slice.sarray_2d, *RESIDUAL_CBAR_BOUNDS),
            mask=residual_mask,
        ),
        data_format="xy",
        axis_bounds=residual_slice.axis_bounds,
        cbar_bounds=RESIDUAL_CBAR_BOUNDS,
        palette_config=residual_palette_config,
        add_cbar=False,
    )
    plot_data.plot_2d_array(
        ax=ax,
        array_2d=mask_slice(
            sarray=numpy.clip(log10_slice.sarray_2d, *CURRENT_DENSITY_CBAR_BOUNDS),
            mask=current_density_mask,
        ),
        data_format="xy",
        axis_bounds=log10_slice.axis_bounds,
        cbar_bounds=CURRENT_DENSITY_CBAR_BOUNDS,
        palette_config=current_density_palette_config,
        add_cbar=False,
    )
    add_color.add_colorbar(
        ax=ax,
        palette=add_color.make_palette(
            config=residual_palette_config,
            value_range=RESIDUAL_CBAR_BOUNDS,
        ),
        label=RESIDUAL_LABEL,
        cbar_side="top",
        cbar_thickness=CBAR_THICKNESS,
        label_size=24,
        label_pad=18.0,
    )
    add_color.add_colorbar(
        ax=ax,
        palette=add_color.make_palette(
            config=current_density_palette_config,
            value_range=CURRENT_DENSITY_CBAR_BOUNDS,
        ),
        label=CURRENT_DENSITY_LABEL,
        cbar_side="bottom",
        cbar_thickness=CBAR_THICKNESS,
        label_size=24,
        label_pad=18.0,
    )
    ax.plot(
        [AXIS_BOUNDS[0][0], AXIS_BOUNDS[0][1]],
        [AXIS_BOUNDS[1][0], AXIS_BOUNDS[1][1]],
        color="black",
        linestyle=":",
        linewidth=0.75,
    )


def format_main_ticks_x(
    tick_value: float,
    _tick_position: int,
) -> str:
    """Label only `MAIN_LABELED_TICK_VALUES_X`; every other major tick is drawn unlabeled."""
    is_labeled = any(numpy.isclose(tick_value, labeled_value) for labeled_value in MAIN_LABELED_TICK_VALUES_X)
    return f"{tick_value:.2f}" if is_labeled else ""


def format_main_ticks_y(
    tick_value: float,
    _tick_position: int,
) -> str:
    """Label only `MAIN_LABELED_TICK_VALUES_Y`; every other major tick is drawn unlabeled."""
    is_labeled = any(numpy.isclose(tick_value, labeled_value) for labeled_value in MAIN_LABELED_TICK_VALUES_Y)
    return f"{tick_value:.2f}" if is_labeled else ""


def configure_main_ticks(
    *,
    ax: manage_plots.PlotAxis,
) -> None:
    for axis in (ax.xaxis, ax.yaxis):
        axis.set_major_locator(MultipleLocator(MAIN_MAJOR_TICK_STEP))
        axis.set_minor_locator(MultipleLocator(MAIN_MINOR_TICK_STEP))
    ax.xaxis.set_major_formatter(FuncFormatter(format_main_ticks_x))
    ax.yaxis.set_major_formatter(FuncFormatter(format_main_ticks_y))
    ax.tick_params(
        which="both",
        color="black",
        labelbottom=SHOW_TICK_LABELS,
        labeltop=False,
        labelleft=SHOW_TICK_LABELS,
        labelright=False,
    )


def configure_zoomin_ticks(
    *,
    ax: manage_plots.PlotAxis,
    label_bottom: bool,
    label_top: bool,
) -> None:
    """Add automatic domain ticks (each zoom region's extent is too small for a fixed step)."""
    for axis in (ax.xaxis, ax.yaxis):
        axis.set_minor_locator(AutoMinorLocator())
    ax.tick_params(
        which="both",
        color="black",
        labelbottom=(label_bottom and SHOW_TICK_LABELS),
        labeltop=(label_top and SHOW_TICK_LABELS),
        labelleft=False,
        labelright=SHOW_TICK_LABELS,
    )


def plot_structures(
    *,
    log10_slice: BoundedSlice,
    residual_slice: BoundedSlice,
) -> mpl_Figure:
    num_zoomin_rows = len(ZOOM_REGIONS)
    num_zoomin_cols = 1
    num_main_rows = num_zoomin_rows
    num_main_cols = num_main_rows
    num_rows = num_main_rows
    num_cols = num_main_cols + num_zoomin_cols
    cell_size_inches = 3.0
    fig_grid = FigureGrid(
        num_rows=num_rows,
        num_cols=num_cols,
        fig_size=(
            cell_size_inches * num_cols,
            cell_size_inches * num_rows,
        ),
    )
    main_ax = fig_grid.plot(
        row_slice=slice(0, num_main_rows),
        col_slice=slice(0, num_main_cols),
    )
    plot_split_main_panel(
        ax=main_ax,
        log10_slice=log10_slice,
        residual_slice=residual_slice,
    )
    configure_main_ticks(ax=main_ax)
    for region_index, zoom_region in enumerate(ZOOM_REGIONS):
        cropped_slice = crop_to_region(
            bounded_slice=log10_slice,
            zoom_region=zoom_region,
        )
        zoom_ax = fig_grid.plot(
            row_slice=slice(region_index, region_index + 1),
            col_slice=slice(num_main_cols, num_cols),
            bounded_slice=cropped_slice,
            add_cbar=False,
        )
        configure_zoomin_ticks(
            ax=zoom_ax,
            label_bottom=(region_index == len(ZOOM_REGIONS) - 1),
            label_top=(region_index == 0),
        )
        overlay_zoomin_box(
            ax=main_ax,
            bounds=cropped_slice.axis_bounds,
        )
    return fig_grid.fig


##
## === PROGRAM MAIN
##


def main() -> None:
    manage_log.set_block_width_mode(mode=manage_log.BlockWidthMode.PRACTICAL)
    style_plots.set_theme(theme=style_plots.Theme.LIGHT)
    manage_io.create_directory(
        directory=FIGURE_PATH.parent,
        verbose=False,
    )
    log10_slice, residual_slice = load_bounded_slices(dataset_path=DATASET_PATH)
    fig = plot_structures(
        log10_slice=log10_slice,
        residual_slice=residual_slice,
    )
    manage_plots.save_figure(
        fig=fig,
        fig_path=FIGURE_PATH,
        dpi=200,
    )


##
## === ENTRY POINT
##

if __name__ == "__main__":
    main()

## } SCRIPT
