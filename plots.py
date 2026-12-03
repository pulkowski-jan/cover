import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

if __name__ == '__main__':
    (xmin1, xmax1), (ymin1, ymax1) = [[0.9639146615, 0.9655927485],[0.02658356119, 0.02704049726]]
    (xmin2, xmax2), (ymin2, ymax2) = [[0.9724384428, 0.9724756369],[0.02090122921, 0.02091981086]]
    (xmin3, xmax3), (ymin3, ymax3) = [[0.9768633507, 0.9769524506],[0.01749561316, 0.01752302975]]

    fig, ax = plt.subplots(figsize=(8, 8))

    for xmin, xmax, ymin, ymax, color in [
            (xmin1, xmax1, ymin1, ymax1, "tab:red"),
            (xmin2, xmax2, ymin2, ymax2, "tab:green"),
            (xmin3, xmax3, ymin3, ymax3, "tab:blue"),
    ]:
        ax.add_patch(Rectangle((xmin, ymin), xmax - xmin, ymax - ymin,
                               edgecolor = color,
                               facecolor = color))

    ax.set_xlim(0.963, 0.977)
    ax.set_ylim(0.017, 0.031)

    ax.set_xlabel('x')
    ax.set_ylabel('y')
    ax.ticklabel_format(axis='both', style='plain')
    ax.grid(True, alpha=0.5)

    fig.tight_layout()
    # fig.savefig('interval_set.pdf', bbox_inches='tight')
    plt.show()
