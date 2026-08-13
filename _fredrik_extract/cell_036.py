#Delete later:
def calc(k, G, C, X, D, kParam, eParam):
    # Create grid of k and energy values
    k_values = np.linspace(kParam[0], kParam[1], 200)
    energy_values = np.linspace(eParam[0], eParam[1], 200)
        
    # Calculate total intensity for each (k, energy) pair
    total_intensity = np.zeros((len(energy_values), len(k_values)))  # Transpose the array

    for i, energy in tqdm(enumerate(energy_values)):
        for j, k in enumerate(k_values):
            total_intensity[i, j]  = TotI(k, G, C, X, D, energy)
    
    return total_intensity


C = [5, 10, 20, 50]
eParams = [(2.135, 2.185)]
kParams = [(1.463,1.475)]
EParam = eParams[0]
kParam = kParams[0]
eArr = [eParams,eParams,eParams,eParams]
kArr = [kParams,kParams,kParams,kParams]

intensities3 = calcI([[k, G, gamma_c*C[0], X, D],[k, G, gamma_c*C[1], X, D],[k, G, gamma_c*C[2], X, D], [k, G, gamma_c*C[3], X, D]], eArr, kArr)

fig,ax=plt.subplots(4,1, figsize=(8,14))
fig.suptitle("Polariton intensities for various cavity linewidths")

kParam = kParams[0]
eParam = eParams[0]
for i, intensity in enumerate(intensities3):
    im = ax[i].imshow(intensity, extent=[kParam[0], kParam[1], EParam[0], EParam[1]], aspect='auto', origin='lower', cmap='Spectral')
    ax[i].set_title(f'$Γ_c = {gamma_c*C[i]:.4e}$')
    ax[i].set_xlabel('k (μm)')
    ax[i].set_ylabel('Energy (eV)')
    
plt.tight_layout()
fig.colorbar(im, ax=ax)