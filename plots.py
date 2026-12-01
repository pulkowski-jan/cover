import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

if __name__ == '__main__':
    (xmin, xmax), (ymin, ymax)  = [
        [-3.620260391, 3.620295672],
        [-0.009964853989, 0.00996485613],
    ]

    fig, ax = plt.subplots(figsize=(10, 4))
    ax.add_patch(Rectangle(
        (xmin, ymin),
        xmax - xmin,
        ymax - ymin,
        facecolor='none',
        edgecolor='tab:red',
    ))

    ax.add_patch(Rectangle(
        (-1, -1),
        2,
        2,
        facecolor='none',
        edgecolor='tab:pink',
    ))

    ax.set_xlim(-4, 4)
    ax.set_ylim(-4, 4)

    ax.set_xlabel('x')
    ax.set_ylabel('y')
    ax.ticklabel_format(axis='both', style='plain')
    ax.grid(True, alpha=0.3)

    fig.tight_layout()
    # fig.savefig('interval_set.pdf', bbox_inches='tight')
    plt.show()
