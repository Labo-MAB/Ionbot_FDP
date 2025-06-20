"""
This module contains functions used to plot the FDP metrics for the different
datasets and databases.
"""

import matplotlib.pyplot as plt
import matplotlib.ticker as mtick


# Size of the rolling window used in average_runs() and get_std_bound()
ROLLING_WINDOW = 250

# Colors used in plot_fdp()
COLORS = {
    "lower": {
        "line": (139 / 255, 91 / 255, 143 / 255),
        "between": (139 / 255, 91 / 255, 143 / 255, 0.35),
    },
    "paired": {
        "line": (114 / 255, 182 / 255, 171 / 255),
        "between": (114 / 255, 182 / 255, 171 / 255, 0.35),
    },
}


def average_runs(df):
    """Use a rolling window to average the FDP metrics across all runs of the
    given dataset"""

    # Make sure df is sorted
    df = df.sort_values("q_value").reset_index()

    cols = ["combined_fdp", "lower_bound_fdp", "paired_fdp", "q_value"]
    averaged_df = df[cols].rolling(window=ROLLING_WINDOW).mean()
    averaged_df["peptide"] = df.peptide
    return averaged_df


def get_std_bound(df):
    """Use a rolling window to calculate the standard deviation of the FDP metrics
    across all runs of the given dataset"""

    # Make sure df is sorted
    df = df.sort_values("q_value").reset_index()

    # Get std
    cols = ["combined_fdp", "lower_bound_fdp", "paired_fdp", "q_value"]
    return df[cols].rolling(window=ROLLING_WINDOW).std()


def get_stats(df, colname):
    "Count the number of identified peptides or proteins at the 1% FDR"

    # Number of peptides discovered at 1% FDR (no duplicate peptides)
    idx = df.index[df["q_value"] < 1]
    count = df[colname][idx].unique().shape[0]

    if idx.size != 0:
        stats = {
            "Total discoveries": count,
            "Lower bound": f"{df['lower_bound_fdp'][idx[-1]]:.2f}%",
            "Paired method": f"{df['paired_fdp'][idx[-1]]:.2f}%",
        }
    else:
        stats = {
            "Total discoveries": count,
            "Lower bound": "0.00%",
            "Paired method": "0.00%",
        }

    return stats


def plot_fdp(
    df,
    title="",
    row_title=None,
    plot_mean=False,
    plot_std=False,
    axe=None,
    add_xlabel=True,
    add_ylabel=True,
    colname="peptide",
):
    "Plot the FDP metrics for the given dataframe"

    if plot_std:
        std = get_std_bound(df)  # plot std on raw df data (i.e. not averaged)
    if plot_mean:
        df = average_runs(df)

    if axe is None:
        fig, ax = plt.subplots(1, 1, figsize=(5, 5))
    else:
        ax = axe

    stats = get_stats(df, colname)

    # Plot results
    ax.plot(
        df["q_value"],
        df["lower_bound_fdp"],
        color=COLORS["lower"]["line"],
        label="Lower Bound",
    )
    ax.plot(
        df["q_value"],
        df["paired_fdp"],
        color=COLORS["paired"]["line"],
        label="Paired method",
    )
    ax.set_ylim(0, 11)
    ax.set_xlim(0, 10)

    if plot_std:
        if not plot_mean:
            raise ValueError("plot_std requires plot_mean to be True")

        ax.fill_between(
            df["q_value"],
            (df["paired_fdp"] + std["paired_fdp"] / 2),
            (df["paired_fdp"] - std["paired_fdp"] / 2),
            color=COLORS["paired"]["between"],
        )

        ax.fill_between(
            df["q_value"],
            (df["lower_bound_fdp"] + std["lower_bound_fdp"] / 2),
            (df["lower_bound_fdp"] - std["lower_bound_fdp"] / 2),
            color=COLORS["lower"]["between"],
        )

    # Remove top and right spines
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    ax.yaxis.set_major_formatter(mtick.PercentFormatter())
    ax.xaxis.set_major_formatter(mtick.PercentFormatter())

    if add_xlabel:
        ax.set_xlabel("FDR threshold", fontsize=15)
    if add_ylabel:
        ax.set_ylabel("Estimated FDP", fontsize=15)

    ax.axline((0, 0), slope=1, color="grey")
    ax.axline((1, 0), (1, ax.get_ylim()[1]), color="grey", linestyle="--")

    # Add stats to figure
    txt = "\n".join([f"{k}: {v}" for k, v in stats.items()])
    ax.text(1.15, 10.5, txt, va="top")

    if row_title is not None:
        ax.text(
            11.5, 5, row_title, rotation=90, fontsize=18, weight="bold", va="center"
        )

    if axe is None:
        if title is not None:
            fig.suptitle(title)
            fig.legend(loc="lower center", bbox_to_anchor=(0.5, -0.1), ncol=3)
            return fig, ax

    else:
        ax.set_title(title, fontsize=18, weight="bold")

    return stats
