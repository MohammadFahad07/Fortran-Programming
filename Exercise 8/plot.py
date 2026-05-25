import numpy as np
import matplotlib.pyplot as plt

# Test with multiple Prandtl numbers
# Run once per Pr value, rename output each time:
# mv output_conv8.bin output_Pr0.1.bin  etc.

cases = [
    {"file": "output_Pr0.001.bin", "Pr": 0.001, "nx": 257},
    {"file": "output_Pr0.1.bin",   "Pr": 0.1,   "nx": 257},
    {"file": "output_Pr1.0.bin",   "Pr": 1.0,   "nx": 257},
    {"file": "output_Pr10.0.bin",  "Pr": 10.0,  "nx": 257},
]
nz = 65

fig, axes = plt.subplots(len(cases), 2, figsize=(14, 3.5*len(cases)))

for row, case in enumerate(cases):
    nx = case["nx"]
    data = np.fromfile(case["file"], dtype=np.float64)
    T_ini = data[:nx*nz].reshape((nz, nx), order='F')
    T_fin = data[nx*nz:].reshape((nz, nx), order='F')

    x = np.linspace(0, (nx-1)/(nz-1), nx)
    z = np.linspace(0, 1, nz)

    for col, (T, label) in enumerate([(T_ini,"Initial"),(T_fin,"Final")]):
        ax = axes[row, col]
        im = ax.pcolormesh(x, z, T, cmap='RdBu_r',
                           vmin=0, vmax=1, shading='auto')
        plt.colorbar(im, ax=ax, label='T')
        ax.set_title(f"Pr={case['Pr']}  —  {label}")
        ax.set_xlabel('x');  ax.set_ylabel('z')

plt.suptitle("Exercise 8: Finite Prandtl Convection  (Ra=10⁶)", fontsize=13)
plt.tight_layout()
plt.savefig("convection8_Pr_comparison.png", dpi=150, bbox_inches='tight')
plt.show()