import numpy as np
import random
import matplotlib.pyplot as plt

def lattice(L):
    p = 0.5
    M = np.array(np.zeros(L))
    M_real = np.outer(M, M)
    i = j = 0
    while (i < L):
        while (j < L):
            r = random.uniform(0, 1)
            if r >= p:
                M_real[i][j] = 1
            j += 1
        j = 0
        i += 1
    return M_real

def label_Hosh_kopel(lattice):
    L = len(lattice[1])
    M = np.array(np.zeros(L))
    M_fake = np.outer(M, M)
    i = j = 0
    label = 1
    while (i < L):
        while (j < L):
            if (j == 0) and (i == 0):
                if lattice[i][j] != 0:
                    M_fake[i][j] = label
                    label += 1

            if (j > 0) and (i == 0):
                if (lattice[i][j] != 0):
                    if (lattice[i][j - 1] == 0):
                        M_fake[i][j] = label
                        label += 1
                    else:
                        M_fake[i][j] = M_fake[i][j - 1]

            if (j == 0) and (i > 0):
                if (lattice[i][j] != 0):
                    if (lattice[i - 1][j] == 0):
                        M_fake[i][j] = label
                        label += 1
                    else:
                        M_fake[i][j] = M_fake[i - 1][j]
                    
            if (j > 0) and (i > 0):
                if lattice[i][j] != 0:
                    if (lattice[i][j - 1] != 0) and (lattice[i - 1][j] != 0):
                        if (M_fake[i][j-1] == M_fake[i-1][j]):
                            M_fake[i][j] = M_fake[i][j-1]
                        else:
                            M_fake[i][j] = max(M_fake[i][j-1],M_fake[i-1][j])
                            M_real = np.matrix.copy(M_fake)
                            k = l = 0
                            while (k < L):
                                while (l < L):
                                    if (M_real[k][l] == max(M_fake[i][j-1], M_fake[i-1][j])):
                                        M_real[k][l] = min(M_fake[i][j-1], M_fake[i-1][j])
                                    l += 1
                                l = 0
                                k += 1
                            M_fake = np.matrix.copy(M_real)

                    elif (lattice[i][j - 1] != 0):
                        M_fake[i][j] = M_fake[i][j-1]
                    elif (lattice[i - 1][j] != 0):
                        M_fake[i][j] = M_fake[i-1][j]
                    else:
                        M_fake[i][j] = label
                        label += 1

            j += 1
        j = 0
        i += 1
    return M_fake

print(label_Hosh_kopel(lattice(10)))