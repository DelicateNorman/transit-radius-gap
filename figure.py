"""The common dilation example in the research note."""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from independent import offsets, experiment, np

ink = "#16304a"
ocean = "#007b74"
fire = "#b64619"
plt.rcParams.update(
    {
        "font.size": 10,
        "text.color": ink,
        "axes.edgecolor": ink,
        "axes.labelcolor": ink,
        "xtick.color": ink,
        "ytick.color": ink,
        "axes.spines.top": False,
        "axes.spines.right": False,
    }
)
fig, (left, right) = plt.subplots(1, 2, figsize=(10.7, 3.95))
fig.subplots_adjust(left=0.089, right=0.981, bottom=0.175, top=0.84, wspace=0.34)
left.set_title(
    "A    Residuals for a 0.1% scale change",
    loc="left",
    color=ink,
    fontsize=12,
    pad=13,
    fontweight=700,
)
right.set_title(
    "B    Approach to the contact scaling",
    loc="left",
    color=ink,
    fontsize=12,
    pad=13,
    fontweight=700,
)
t = np.linspace(0.31, 1.07, 921)
h = 0.001
rows = np.array(list(experiment()))
for ax in (left, right):
    ax.grid(axis="y", color="#d3e0e3", lw=0.7)
    ax.set_axisbelow(True)
for q, label in [(0.4, "inner"), (1, "outer")]:
    left.axvline(q, color="#8197a0", lw=0.8, ls="--")
    left.text(
        q,
        0.97,
        label,
        ha="center",
        va="top",
        fontsize=9,
        transform=left.get_xaxis_transform(),
        bbox={"facecolor": "white", "edgecolor": "none", "pad": 1},
    )
for j, (k, color) in enumerate([(1 / 8, ocean), (19 / 128, fire)]):
    z = np.sqrt((1 + k) ** 2 - 4 * k * (1 - t * t) / (1 - 0.4**2))
    left.plot(
        t,
        1e6 * offsets(k, h, z),
        color=color,
        lw=2 if not j else 1.7,
        ls="-" if j else "--",
    )
    right.semilogx(
        rows[:, 0],
        rows[:, j + 1] / rows[:, 0] ** (4 / 3),
        color=color,
        marker=["o", "s"][j],
        ms=5,
        lw=1.7,
        label=["$k_1=1/8$", "$k_2=19/128$"][j],
        ls="-" if j else "--",
    )
left.set(
    xlabel="Time from mid-transit,  $t/T$",
    ylabel="Change in fractional loss  (ppm)",
    ylim=(-22, 24),
)
right.set(
    xlabel="Fractional change in scale,  $h$",
    ylabel=r"Sampled peak $|\Delta L|\,/\,h^{4/3}$",
    ylim=(0.154, 0.235),
)
right.legend(loc="lower left", frameon=False)
fig.savefig("transit.png", dpi=190)
