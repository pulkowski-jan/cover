import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

if __name__ == '__main__':
    ms = [
        [[0.9647537037, 0.9647537437],[0.02681201627, 0.0268120318]],
        [[0.9647537323, 0.9647537612],[0.02681200292, 0.02681200978]],
        [[0.9647536383, 0.9647536624],[0.02681207873, 0.02681208184]],
        [[0.964753982, 0.9647540042], [0.02681181658, 0.02681181808]],
        [[0.96475274, 0.9647527626],  [0.02681276951, 0.02681277055]]]


    fig, ax = plt.subplots(figsize=(8, 8))

    for x, y in ms:
        xMin, xMax = x
        yMin, yMax = y
        ax.add_patch(Rectangle((xMin, yMin), xMax - xMin, yMax - yMin,
                               edgecolor = "tab:green",
                               facecolor = "tab:red"))

    ax.set_xlim(0.96475273, 0.9647537625)
    ax.set_ylim(0.026812, 0.02681278)

    ax.set_xlabel('x')
    ax.set_ylabel('y')
    ax.ticklabel_format(axis='both', style='plain')
    ax.grid(True, alpha=0.5)

    fig.tight_layout()
    plt.show()
