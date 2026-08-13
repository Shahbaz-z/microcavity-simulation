import math
from matplotlib.patches import Rectangle

gamma_c = 7.418957635740853e-05#0.003 FROM TMM CALCULATIONS

def PolI(k, G, C, X, D, E):
    
    eigenvectors     = eigh(Ham(k, G, C, X, D))[1]
    first_components = eigenvectors[:, 0]
    first_eigenvect  = eigenvectors[0, :]
    comp = np.abs(first_components)**2
    vect = np.abs(first_eigenvect)**2
    
    gamma_squared = np.abs(gamma(k, G, C, X, D))**2
    energy_squared = (E-E0(k, G, C, X, D))**2
    dispersion = gamma_squared/(gamma_squared + energy_squared)
    dispersion = gamma_squared/(gamma_squared + energy_squared)
        
    return vect*dispersion
    
def TotI(k, G, C, X, D, E):
    P = PolI(k, G, C, X, D, E)
    return np.sum(P)