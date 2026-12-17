import src.read_util as ru
import numpy as np


def rExpct(psi: ru.Spatial_quantity3D,
           ranges=((0, -1), (0, -1), (0, -1))):

    r_expct = 0
    curr_norm = 0
    for i in range(ranges[0][0], ranges[0][1]):
        for j in range(ranges[1][0], ranges[1][1]):
            for k in range(ranges[2][0], ranges[2][1]):

                r = psi.blc + [i + 1, j+1, k+1]*psi.dr

                r_expct += r*np.abs(psi.values[i, j, k])**2
                curr_norm += np.abs(psi.values[i, j, k])**2

    return r_expct
