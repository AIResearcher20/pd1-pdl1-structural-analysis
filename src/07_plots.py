import json
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

RESULTS = Path("results")
PLOTS = RESULTS / "plots"


def load(path):
    with open(path) as f:
        return json.load(f)


def plot_bsa():
    labels = ["4ZQK", "5IUS A+C", "5IUS B+D"]
    keys = ["4zqk", "5ius_AC", "5ius_BD"]
    totals = []
    per_partner = []
    for k in keys:
        d = load(RESULTS / k / "bsa.json")
        totals.append(d["bsa_total"])
        per_partner.append(d["bsa_per_partner"])

    fig, ax = plt.subplots(figsize=(6, 4))
    x = np.arange(len(labels))
    width = 0.35
    ax.bar(x - width/2, totals, width, label="BSA total")
    ax.bar(x + width/2, per_partner, width, label="BSA per partner")
    ax.set_xticks(x)
    ax.set_xticklabels(labels)
    ax.set_ylabel("Area (A^2)")
    ax.set_title("Buried surface area")
    ax.legend()
    fig.tight_layout()
    fig.savefig(PLOTS / "bsa_comparison.png", dpi=150)
    plt.close(fig)


def plot_contact_matrix():
    d = load(RESULTS / "5ius_contact_matrix" / "contact_matrix.json")
    pairs = ["A-C", "A-D", "B-C", "B-D"]
    cutoffs = ["4.0", "4.5", "5.0"]
    data = np.zeros((len(pairs), len(cutoffs)))
    for i, p in enumerate(pairs):
        for j, c in enumerate(cutoffs):
            data[i, j] = d[p][c]["atom_contact_pairs"]

    fig, ax = plt.subplots(figsize=(5, 4))
    im = ax.imshow(data, aspect="auto", cmap="YlOrRd")
    ax.set_xticks(range(len(cutoffs)))
    ax.set_xticklabels([c + " A" for c in cutoffs])
    ax.set_yticks(range(len(pairs)))
    ax.set_yticklabels(pairs)
    ax.set_title("5IUS inter-chain contacts")
    for i in range(len(pairs)):
        for j in range(len(cutoffs)):
            ax.text(j, i, int(data[i, j]), ha="center", va="center")
    fig.colorbar(im, ax=ax, label="Atom contact pairs")
    fig.tight_layout()
    fig.savefig(PLOTS / "contact_matrix_5ius.png", dpi=150)
    plt.close(fig)


def plot_interface_residues():
    labels = ["4ZQK", "5IUS A+C", "5IUS B+D"]
    keys = ["4zqk", "5ius_AC", "5ius_BD"]
    pd1 = []
    pdl1 = []
    for k in keys:
        d = load(RESULTS / k / "interface_4.5.json")
        if k == "4zqk":
            pd1.append(len(d["interface_residues_b"]))
            pdl1.append(len(d["interface_residues_a"]))
        else:
            pd1.append(len(d["interface_residues_a"]))
            pdl1.append(len(d["interface_residues_b"]))

    fig, ax = plt.subplots(figsize=(6, 4))
    x = np.arange(len(labels))
    width = 0.35
    ax.bar(x - width/2, pd1, width, label="PD-1")
    ax.bar(x + width/2, pdl1, width, label="PD-L1")
    ax.set_xticks(x)
    ax.set_xticklabels(labels)
    ax.set_ylabel("Interface residue count")
    ax.set_title("Interface residues at 4.5 A")
    ax.legend()
    fig.tight_layout()
    fig.savefig(PLOTS / "interface_residues.png", dpi=150)
    plt.close(fig)


def plot_salt_bridges():
    labels = ["4ZQK", "5IUS A+C", "5IUS B+D"]
    keys = ["4zqk", "5ius_AC", "5ius_BD"]
    arg_lys = []
    his = []
    for k in keys:
        d = load(RESULTS / k / "salt_bridges.json")
        arg_lys.append(d["arg_lys_asp_glu_count"])
        his.append(d["his_asp_glu_count"])

    fig, ax = plt.subplots(figsize=(6, 4))
    x = np.arange(len(labels))
    width = 0.35
    ax.bar(x - width/2, arg_lys, width, label="Arg/Lys-Asp/Glu")
    ax.bar(x + width/2, his, width, label="His-Asp/Glu")
    ax.set_xticks(x)
    ax.set_xticklabels(labels)
    ax.set_ylabel("Contact count")
    ax.set_title("Salt bridge contacts")
    ax.legend()
    fig.tight_layout()
    fig.savefig(PLOTS / "salt_bridges.png", dpi=150)
    plt.close(fig)


def main():
    PLOTS.mkdir(parents=True, exist_ok=True)
    plot_bsa()
    plot_contact_matrix()
    plot_interface_residues()
    plot_salt_bridges()
    print("Plots written to {}".format(PLOTS))


if __name__ == "__main__":
    main()
