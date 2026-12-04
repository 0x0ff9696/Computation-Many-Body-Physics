import numpy as np
import random
import matplotlib.pyplot as plt

def lattice(L, p):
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

def no_clusters(cluster_label):
    Labels = []
    for i in cluster_label:
        for j in i:
            if j not in Labels:
                Labels.append(j)
    return Labels

def max_cluster_no(Cluster_label):
    Label = no_clusters(Cluster_label)
    count = {l: 0 for l in Label if l != 0}
    for row in Cluster_label:
        for val in row:
            if val != 0:
                count[val] += 1
    return max(count, key=count.get) if count else 0

def percolating_cluster(Cluster_label):
    m = max_cluster_no(Cluster_label)
    t = len(Cluster_label)
    #vertical cluster case
    row1 = Cluster_label[0]
    rowL = Cluster_label[t-1]
    #check if max cluster is in first row
    k = False
    for i in row1:
        if (i==m):
            k=True
    g = False
    for i in rowL:
        if (i == m):
            g = True
    if (k == True and g == True):
        return True
    else:
         return False

def Percolation_prob(N):
    lattices = []
    for i in range(N):
        p = random.uniform(0, 1)
        l = lattice(3, p)
        lattices.append(label_Hosh_kopel(l))
    Percolating_lattices = 0
    for i in lattices:
        if (percolating_cluster(i) == True):
            Percolating_lattices += 1
    perc_prob = Percolating_lattices / N
    return perc_prob

print(label_Hosh_kopel(lattice(4, 0.3)))

# def Cluster_strength()