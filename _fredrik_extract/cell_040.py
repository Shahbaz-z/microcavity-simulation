# 3 phonon backgrounds
P1 = Phonon(energyR[:-553], masterFit2[-2][0], masterFit2[-1], 2.115) # 2.115 from experimental data
P2 = Phonon(energyR[:-553], masterFit2[-2][1], masterFit2[-1], energyR[valleys[0]])
P3 = Phonon(energyR[:-553], masterFit2[-2][2], masterFit2[-1], energyR[valleys[2]])
P  = P1 + P2 + P3

def a(E):
    # Find index of closest matching value
    #index = np.abs(energyR[:-553] - E).argmin()
    #return P[index]
    
    E = np.array([E])
    
    
    P1 = Phonon(E, masterFit2[-2][0], masterFit2[-1], 2.115) # 2.115 from experimental data
    P2 = Phonon(E, masterFit2[-2][1], masterFit2[-1], energyR[valleys[0]])
    P3 = Phonon(E, masterFit2[-2][2], masterFit2[-1], energyR[valleys[2]])
    P  = P1 + P2 + P3
    return P[0]
    
    
    
    
def absorptionCoeff(E):
    lam = 1239.8 / E
    lamCM = lam*10**-7
    return a(E)*lamCM/(4*np.pi)

def gamma_c(E, param):
    return absorptionCoeff(E)*param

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

kParam =  (1.463,1.475)      #1.4625,1.474)
EParam =  (2.135, 2.185)   #(2.135, 2.17)





# Create grid of k and energy values
k_values = np.linspace(kParam[0], kParam[1], 300)
energy_values = np.linspace(EParam[0], EParam[1], 300)

# Calculate total intensity for each (k, energy) pair
total_intensity2 = np.zeros((len(energy_values), len(k_values)))  # Transpose the array


gamma_values = []
for i, energy in tqdm(enumerate(energy_values)):
    c = gamma_c(energy, 1.37791145)
    gamma_values.append(c)
    for j, k in enumerate(k_values):
        total_intensity2[i, j] = TotI(k, G, c, X, D, energy)

fig, ax = plt.subplots(2,1, figsize=(8,10))

im = ax[1].imshow(total_intensity2, extent=[kParam[0], kParam[1], EParam[0], EParam[1]], aspect='auto', origin='lower', cmap='Spectral')
ax[1].set_xlabel('k (μm)')
ax[1].set_ylabel('Energy (eV)')
ax[1].set_title('Total Intensity with variable $Γ_c$')
ax[0].plot(energy_values, gamma_values)
ax[0].set_title("Energy dependent cavity linewidth")
ax[0].set_xlabel("Energy (eV)")
ax[0].set_ylabel("$Γ_c (eV)$")
fig.colorbar(im, ax=ax)
