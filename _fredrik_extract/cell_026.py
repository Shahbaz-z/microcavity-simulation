# Cavity energy
def EcS(k, gamma_c):
    return k**2 - 1j * gamma_c

# Exciton energy
def ExS(k, gamma_x, detuning):
    return detuning - 1j * gamma_x

# 12 x 12 Ham, diag = Ec, Ex1, Ex2, ..., -g in rest of column 0 and row 0
def HamS(k, g, gamma_c, gamma_x, detuning):
    
    out = np.identity(2, dtype="complex")
    out[0,0] = Ec(k, gamma_c)
    out[1,1] = Ex(k,gamma_x,detuning)
    out[1,0] = -g
    out[0,1] = -g
                 
    return out

# Real eigenvalues
def E0S(k, G, C, X, D):
    eigenvalues, _ = eigh(Ham(k, G, C, X, D))
    return np.real(eigenvalues)

# Imaginary eigenvalues
def gammaS(k, G, C, X, D):
    eigenvalues, _ = eig(Ham(k, G, C, X, D))
    return np.imag(eigenvalues)

# Constants
gamma_c = 0.003
g = 1
gamma_x = 1
detuning = 4