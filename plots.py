import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

if __name__ == '__main__':
    (xMin1, xMax1), (yMin1, yMax1) = [[0.9639146615, 0.9655927485],[0.02658356119, 0.02704049726]]
    (xMin2, xMax2), (yMin2, yMax2) = [[0.9724384428, 0.9724756369],[0.02090122921, 0.02091981086]]
    (xMin3, xMax3), (yMin3, yMax3) = [[0.9768633507, 0.9769524506],[0.01749561316, 0.01752302975]]

    fig, ax = plt.subplots(figsize=(8, 8))

    for xMin, xMax, yMin, yMax, color in [
            (xMin1, xMax1, yMin1, yMax1, "tab:red"),
            (xMin2, xMax2, yMin2, yMax2, "tab:green"),
            (xMin3, xMax3, yMin3, yMax3, "tab:blue"),
    ]:
        ax.add_patch(Rectangle((xMin, yMin), xMax - xMin, yMax - yMin,
                               edgecolor = color,
                               facecolor = color))

    ax.set_xlim(0.963, 0.977)
    ax.set_ylim(0.017, 0.031)

    ax.set_xlabel('x')
    ax.set_ylabel('y')
    ax.ticklabel_format(axis='both', style='plain')
    ax.grid(True, alpha=0.5)

    fig.tight_layout()
    plt.show()
