## { SCRIPT

##
## === DEPENDENCIES
##

## stdlib
from pathlib import Path
from typing import Any

## third-party
import numpy
from numpy.typing import NDArray

## personal
from jormi.ww_plots import manage_plots

##
## === CONFIGURATION
##

## isothermal run: `gamma=1` in `&eos_init_pars` and `cs0=1` in code units, so the Mach number is `urms`
SOUND_SPEED = 1.0

## column order is set by `print.in`; Pencil writes one row every `it1` steps
COLUMN_INDICES = {
    "time": 1,
    "urms": 3,
    "brms": 5,
    "rhom": 10,
}

## inputs and outputs
ROOT_DIR: Path = Path(__file__).parents[1]
DATASET_PATH: Path = ROOT_DIR / "datasets/ssd-128-gpu_time_series.dat"
FIGURE_PATH: Path = ROOT_DIR / "figures/ssd-128-gpu-energy-evolution.png"

##
## === DATA
##


def read_time_series(
    *,
    file_path: Path,
) -> dict[str, NDArray[Any]]:
    """Read a Pencil `time_series.dat` into the quantities the figure needs.

    Energies are per unit volume in code units, where Pencil sets the vacuum permeability to one.
    `e_kin` uses the mean density rather than the true `<rho u^2>`, which Pencil does not print;
    the two agree while density fluctuations stay small, as they do at this Mach number.
    """
    table = numpy.loadtxt(file_path, comments="#")
    time_values = table[:, COLUMN_INDICES["time"]]
    urms_values = table[:, COLUMN_INDICES["urms"]]
    brms_values = table[:, COLUMN_INDICES["brms"]]
    rhom_values = table[:, COLUMN_INDICES["rhom"]]
    e_kin_values = 0.5 * rhom_values * urms_values**2
    e_mag_values = 0.5 * brms_values**2
    ## the flow starts from rest, so the first row would divide by zero
    e_ratio_values = numpy.full_like(e_mag_values, numpy.nan)
    is_flowing = e_kin_values > 0.0
    e_ratio_values[is_flowing] = e_mag_values[is_flowing] / e_kin_values[is_flowing]
    return {
        "time": time_values,
        "mach": urms_values / SOUND_SPEED,
        "e_kin": e_kin_values,
        "e_mag": e_mag_values,
        "e_ratio": e_ratio_values,
    }

##
## === FIGURE
##


def plot_energy_evolution() -> None:
    """Mach number, kinetic and magnetic energy, and their ratio for the 128^3 GPU dynamo run."""
    series = read_time_series(file_path=DATASET_PATH)
    fig, axs = manage_plots.create_figure(
        num_rows=4,
        num_cols=1,
        axis_shape=(4, 6),
        share_x=True,
    )
    axs = axs[:, 0]
    panels = (
        ("mach", r"$\mathcal{M}$", "linear"),
        ("e_kin", r"$E_\mathrm{kin}$", "linear"),
        ("e_mag", r"$E_\mathrm{mag}$", "log"),
        ("e_ratio", r"$E_\mathrm{mag} / E_\mathrm{kin}$", "log"),
    )
    for panel_index, (quantity, axis_label, y_scale) in enumerate(panels):
        ax = axs[panel_index]
        ax.plot(
            series["time"],
            series[quantity],
            color="black",
            linewidth=1.5,
        )
        ax.set_yscale(y_scale)
        ax.set_ylabel(axis_label)
    axs[-1].set_xlabel(r"$t$")
    manage_plots.save_figure(fig=fig, fig_path=FIGURE_PATH, dpi=200)

##
## === PROGRAM MAIN
##


def main() -> None:
    plot_energy_evolution()

##
## === ENTRY POINT
##

if __name__ == "__main__":
    raise SystemExit(
        main(),
    )

## } SCRIPT
