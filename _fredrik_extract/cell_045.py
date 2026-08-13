def cavtrnTM6(theta0, ri, d, lambda_0):
    numinterf = len(d)  # number of thicknesses of intermediate layers
    nummed = len(ri)  # number of layers

    thetar0 = np.deg2rad(theta0)  # angle in radians

    T_p = np.eye(2, dtype="complex")  # first transfer matrix

    for p in range(numinterf):
        thetar1, T_01 = intrftrn(thetar0, ri[p], ri[p + 1])  # transmission from air to first interface
        T_1 = medtrn(thetar1, ri[p + 1], d[p], lambda_0)  # Transmission through medium 1
        thetar0 = thetar1
        T_p = T_p@T_01@T_1

    thetar1, T_exitint = intrftrn(thetar0, ri[numinterf], ri[numinterf + 1])  # transmission from air to first interface
    T_p = T_p@T_exitint

    T_0N = T_p  # final transfer matrix
    r_0N = T_0N[1, 0] / T_0N[0, 0]  # reflection coeff
    t_0N = 1 / T_0N[0, 0]  # transmisson coeff

    return r_0N, t_0N

def intrftrn(thetari, ni, nj):
    thetarj = np.arcsin((ni) * np.sin(thetari) / (nj))  # using Snell's law for the next medium
    
    # for TM polarization or p polarized or E-field parallel to plane of incidence
    r_ij = ((nj * np.cos(thetari) - ni * np.cos(thetarj)) / (nj * np.cos(thetari) + ni * np.cos(thetarj)))
    t_ij = (2 * ni * np.cos(thetari) / (nj * np.cos(thetari) + ni * np.cos(thetarj)))

    T_ij = 1 / t_ij * np.array([[1, r_ij], [r_ij, 1]], dtype="complex")  # Transfer matrix
    
    return thetarj, T_ij

def medtrn(thetarj, nj, d_j, lambda_0):
    phi_j = 2 * np.pi * nj * d_j * np.cos(thetarj) / lambda_0  # calculating phase difference
    
    T_j = np.array([[np.exp(1j * phi_j), 0], [0, np.exp(-1j * phi_j)]], dtype="complex")  # Transfer matrix
    
    return T_j