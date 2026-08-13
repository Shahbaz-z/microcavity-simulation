gamma_c = 7.418957635740853e-05#0.003 FROM TMM CALCULATIONS

def calc(k, G, C, X, D, kParam, eParam):
    # Create grid of k and energy values
    k_values = np.linspace(kParam[0], kParam[1], 200)
    energy_values = np.linspace(eParam[0], eParam[1], 200)
        
    # Calculate total intensity for each (k, energy) pair
    total_intensity = np.zeros((len(energy_values), len(k_values)))  # Transpose the array

    for i, energy in tqdm(enumerate(energy_values)):
        for j, k in enumerate(k_values):
            total_intensity[i, j]  = TotI(k, G, gamma_c, X, D, energy)
    
    return total_intensity

def calcI(params, eArr, kArr):
    out = []
    
    for i,param in enumerate(params):
        eParams = eArr[i]
        kParams = kArr[i]
        
        for n,eParam in enumerate(eParams):
            kParam = kParams[n]
            out.append(calc(*param, kParam, eParam))
        
    return out

eParams = [(2.135, 2.185), (2.1675, 2.1765)]
kParams = [(1.463,1.475), (1.47225, 1.475)]

eArr = [eParams, eParams]
kArr = [kParams, kParams]

intensities1 = calcI([[k, G, gamma_c, X, D], [k, [0 for g in G], gamma_c, X, D]], eArr, kArr)

fig, ax = plt.subplots(4,1, figsize=(8,12))
ax = ax.flatten()

for i, intensity in enumerate(intensities1):
    if i == 0 or i == 2:
        kParam = kParams[0]
        eParam = eParams[0]
    if i == 1 or i == 3:
        kParam = kParams[1]
        eParam = eParams[1]
        
    
    im = ax[i].imshow(intensity, extent=[kParam[0], kParam[1], eParam[0], eParam[1]], aspect='auto', origin='lower', cmap='Spectral')
    ax[i].set_xlabel('k (μm)')
    ax[i].set_ylabel('Energy (eV)')
    
    # Add zoom box to the second set of subplots
    if i == 0 or i == 2:
        rect = Rectangle((kParams[1][0], eParams[1][0]), kParams[1][1] - kParams[1][0],
                             eParams[1][1] - eParams[1][0], linewidth=1, edgecolor='black', facecolor='none',
                             linestyle='--')
        ax[i].add_patch(rect)
    
ax[0].set_title("With coupling")
ax[2].set_title("Without coupling")
ax[1].set_title("Zoomed in on end")
ax[3].set_title("Zoomed in on end")
plt.suptitle(f"Polariton intensity, $Γ_c = {gamma_c:.3e}$")
plt.subplots_adjust(wspace=0.3, hspace=0.35, top=0.91)    
fig.colorbar(im, ax=ax)


