import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

if __name__ == '__main__':
    (xmin1, xmax1), (ymin1, ymax1) = [[0.9647533476, 0.9647540998],[0.02681174296, 0.02681230511]]
    (xmin2, xmax2), (ymin2, ymax2) = [[0.9724564573, 0.9724576221],[0.02091009786, 0.02091094238]]
    (xmin3, xmax3), (ymin3, ymax3) = [[0.9769076512, 0.976908155],[0.01750914063, 0.01750950078]]

    fig, ax = plt.subplots(figsize=(8, 8))

    for xmin, xmax, ymin, ymax, color in [
            (xmin1, xmax1, ymin1, ymax1, "tab:red"),
            (xmin2, xmax2, ymin2, ymax2, "tab:green"),
            (xmin3, xmax3, ymin3, ymax3, "tab:blue"),
    ]:
        width = xmax - xmin
        height = ymax - ymin
        scale = max(width, height)
        w, h = width / scale, height / scale

        marker = [
            (-w / 2, -h / 2),
            ( w / 2, -h / 2),
            ( w / 2,  h / 2),
            (-w / 2,  h / 2),
            (-w / 2, -h / 2),
        ]

        ax.scatter(
            (xmin + xmax) / 2,
            (ymin + ymax) / 2,
            marker=marker,
            s=200,
            color=color,
            linewidths=0,
        )

    ax.set_xlim(0.964, 0.978)
    ax.set_ylim(0.017, 0.031)

    ax.set_xlabel('x')
    ax.set_ylabel('y')
    ax.ticklabel_format(axis='both', style='plain')
    ax.grid(True, alpha=0.3)

    fig.tight_layout()
    # fig.savefig('interval_set.pdf', bbox_inches='tight')
    plt.show()
