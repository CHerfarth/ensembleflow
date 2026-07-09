#!/usr/bin/env python3
"""Dummy analysis module for production trajectories."""

import argparse
import logging
import os
import sys

import matplotlib as mpl
import matplotlib.pyplot as plt
from mdflow import utils
from mdflow.filenames import TrajectoryType

mpl.use("Agg")

logger = logging.getLogger(__name__)

STEP = "Step"
# (stats column, plot title, output filename) for each metric we plot.
PLOTS = (
    ("Potential Energy (kJ/mole)", "Potential energy", "pot_energy.png"),
    ("Kinetic Energy (kJ/mole)", "Kinetic energy", "kin_energy.png"),
    ("Total Energy (kJ/mole)", "Total energy", "tot_energy.png"),
    ("Temperature (K)", "Temperature", "temperature.png"),
)


def _plot_metric(ax, entries, column, title):
    """Plot ``column`` vs. step on ``ax`` for each ``(label, stats)`` entry."""
    for label, stats in entries:
        if column not in stats.columns or STEP not in stats.columns:
            logger.warning("Skipping %r in %s plot: missing column", label, title)
            continue
        ax.plot(stats[STEP], stats[column], label=label)
    ax.set_xlabel("Step")
    ax.set_ylabel(column)


def plot_stats(traj_data, output_dir):
    """Plot potential energy and temperature of all trajectories."""
    entries = [
        (system_data.get("name", f"trajectory {i}"), stats)
        for i, (system_data, stats, _dcd_file) in enumerate(traj_data)
    ]
    for column, title, filename in PLOTS:
        fig, ax = plt.subplots(figsize=(8, 5))
        _plot_metric(ax, entries, column, title)
        ax.set_title(f"{title} of all trajectories")
        if ax.has_data():
            ax.legend(fontsize="small")
        fig.tight_layout()
        out_path = os.path.join(output_dir, filename)
        fig.savefig(out_path, dpi=150)
        plt.close(fig)
        logger.info("Wrote %s", out_path)


def plot_individual_stats(traj_data, output_dir):
    """Plot potential energy and temperature for each trajectory separately."""
    for system_data, stats, _dcd_file in traj_data:
        traj_index = system_data["traj_index"]
        label = system_data.get("name", f"trajectory {traj_index}")
        traj_dir = os.path.join(output_dir, f"traj_{traj_index}")
        os.makedirs(traj_dir, exist_ok=True)
        for column, title, filename in PLOTS:
            fig, ax = plt.subplots(figsize=(8, 5))
            _plot_metric(ax, [(label, stats)], column, title)
            ax.set_title(f"{title} — {label}")
            fig.tight_layout()
            out_path = os.path.join(traj_dir, filename)
            fig.savefig(out_path, dpi=150)
            plt.close(fig)
            logger.info("Wrote %s", out_path)


def analyze(traj_data, output_dir):
    plot_stats(traj_data, output_dir)
    plot_individual_stats(traj_data, output_dir)


def main():
    parser = argparse.ArgumentParser(
        description="",
    )

    parser.add_argument(
        "--traj_dirs",
        nargs="+",
        help="Directories with all trajectory data",
        required=True,
    )
    parser.add_argument(
        "--output_dir",
        help="Output directory",
        required=True,
    )
    parser.add_argument(
        "--mdconfig",
        help="Path to the MD configuration YAML file.",
        required=True,
    )
    args = parser.parse_args()

    traj_data = []

    for traj_dir in args.traj_dirs:
        if (
            utils.system_data_present(traj_dir)
            and utils.trajectory_stats_present(traj_dir)
            and utils.trajectory_present(traj_dir, TrajectoryType.PRODUCTION)
        ):
            system_data = utils.get_system_data(traj_dir)
            stats = utils.load_trajectory_stats(traj_dir)
            dcd_file = utils.get_trajectory_filepath(
                traj_dir,
                TrajectoryType.PRODUCTION,
            )
            traj_data.append((system_data, stats, dcd_file))

    analyze(traj_data, args.output_dir)

    logger.info("Analysis complete.")


if __name__ == "__main__":
    root_logger = logging.getLogger()
    root_logger.setLevel(logging.INFO)

    console_handler = logging.StreamHandler(sys.stdout)
    console_formatter = logging.Formatter("%(levelname)s: %(message)s")
    console_handler.setFormatter(console_formatter)
    root_logger.addHandler(console_handler)
    main()
