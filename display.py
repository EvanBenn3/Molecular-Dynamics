import pandas as pd
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d import Axes3D
import numpy as np

# Load data
data = pd.read_csv("atoms.csv")
bonds = pd.read_csv("bonds.csv")

color_map = {
    'H': 'gray',
    'C': 'black',
    'O': 'red',
    'N': 'blue'
}

steps = sorted(data['step'].unique())
fig = plt.figure()
ax = fig.add_subplot(111, projection='3d')

for step in steps:
    frame = data[data['step'] == step]  # select all atoms at this step
    ax.clear()  # clear previous frame

    # Scatter atoms colored by type
    colors = [color_map[t] for t in frame['type']]
    ax.scatter(frame['x'], frame['y'], frame['z'], c=colors, s=5000)

    # Draw bonds
    for _, bond in bonds.iterrows():
        a1 = frame[frame['atom_id'] == bond['atom1']].iloc[0]
        a2 = frame[frame['atom_id'] == bond['atom2']].iloc[0]

        bond_order = bond['bond_order']

        # Compute a small offset perpendicular to the bond
        dx, dy, dz = a2['x'] - a1['x'], a2['y'] - a1['y'], a2['z'] - a1['z']
        length = np.sqrt(dx**2 + dy**2 + dz**2)
        if length == 0:
            offset = np.array([0, 0, 0])
        else:
            offset = np.array([-dy, dx, 0]) * 0.05 / length

        # Draw multiple lines for multiple bonds
        for i in range(bond_order):
            factor = (i - (bond_order - 1) / 2)  # centers the lines
            ax.plot([a1['x'] + factor * offset[0], a2['x'] + factor * offset[0]],
                    [a1['y'] + factor * offset[1], a2['y'] + factor * offset[1]],
                    [a1['z'] + factor * offset[2], a2['z'] + factor * offset[2]],
                    color='gray')

    # Set axes limits (adjust to your system size)
    ax.set_xlim(-1, 1)
    ax.set_ylim(-1, 1)
    ax.set_zlim(-1, 1)

    plt.pause(0.016)  # pause to animate

plt.show()
