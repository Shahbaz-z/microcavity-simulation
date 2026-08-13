eParams = [(2.135, 2.185), (2.1675, 2.173)]
kParams = [(1.463,1.475), (1.47225, 1.474)]


eParams2 = [(2.135, 2.185), (2.169, 2.173)]
kParams2 = [(1.463,1.475), (1.4690, 1.472)]

eArr = [eParams, eParams2]
kArr = [kParams, kParams2]

factor1 = 0.01
factor2 = 3.5

intensities2 = calcI([[k, G, gamma_c*factor1, [x*factor1 for x in X], D], [k, [g*factor2 for g in G], gamma_c, X, D]], eArr, kArr)

fig, ax = plt.subplots(4,1, figsize=(8,12))
ax = ax.flatten()

for i, intensity in enumerate(intensities2):
    if i == 0:
        kParam = kParams[0]
        eParam = eParams[0]
    if i == 2:
        kParam = kParams2[0]
        eParam = eParams2[0]
    if i == 1:
        kParam = kParams[1]
        eParam = eParams[1]
    if i == 3:
        kParam = kParams2[1]
        eParam = eParams2[1]
        
    im = ax[i].imshow(intensity, extent=[kParam[0], kParam[1], eParam[0], eParam[1]], aspect='auto', origin='lower', cmap='Spectral')
    ax[i].set_xlabel('k (μm)')
    ax[i].set_ylabel('Energy (eV)')
    
    # Add zoom box to the second set of subplots
    if i == 0:
        rect = Rectangle((kParams[1][0], eParams[1][0]), kParams[1][1] - kParams[1][0],
                             eParams[1][1] - eParams[1][0], linewidth=1, edgecolor='black', facecolor='none',
                             linestyle='--')
        ax[i].add_patch(rect)
        
    # Add zoom box to the second set of subplots
    if i == 2:
        rect = Rectangle((kParams2[1][0], eParams2[1][0]), kParams2[1][1] - kParams2[1][0],
                             eParams2[1][1] - eParams2[1][0], linewidth=1, edgecolor='black', facecolor='none',
                             linestyle='--')
        ax[i].add_patch(rect)
    
ax[0].set_title("Decreased linewidths")
ax[2].set_title("Increased coupling factors")
ax[1].set_title("Zoomed in on end")
ax[3].set_title("Zoomed in on end")
plt.suptitle(f"Polariton intensity, $Γ_c = {gamma_c:.3e}$")
plt.subplots_adjust(wspace=0.3, hspace=0.35, top=0.91)    
fig.colorbar(im, ax=ax)