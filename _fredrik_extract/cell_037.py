import string

fig, ax = plt.subplots(3,3, figsize = (14,7))
ax = ax.flatten()
eParams = [(2.135, 2.185), (2.1675, 2.1765)]
kParams = [(1.463,1.475), (1.47225, 1.475)]
for i, intensity in enumerate(intensities1[:-2]):
    if i == 0 or i == 2:
        kParam = kParams[0]
        eParam = eParams[0]
    if i == 1 or i == 3:
        kParam = kParams[1]
        eParam = eParams[1]
        
    im = ax[i].imshow(intensity, extent=[kParam[0], kParam[1], eParam[0], eParam[1]], aspect='auto', origin='lower', cmap='Spectral')
    ax[i].set_xticks((np.linspace(kParam[0], kParam[1], 3)))
    
    # Add zoom box to the second set of subplots
    if i == 0 or i == 2:
        rect = Rectangle((kParams[1][0], eParams[1][0]), kParams[1][1] - kParams[1][0],
                             eParams[1][1] - eParams[1][0], linewidth=1, edgecolor='black', facecolor='none',
                             linestyle='--')
        ax[i].add_patch(rect)
    
ax[0].set_title(f"With coupling, $Γ_c = {gamma_c:.2e}$", fontweight='bold')
ax[1].set_title("Zoomed in on end of A", fontweight='bold')

eParams = [(2.135, 2.185), (2.1675, 2.173)]
kParams = [(1.463,1.475), (1.47225, 1.474)]
eParams2 = [(2.135, 2.185), (2.169, 2.173)]
kParams2 = [(1.463,1.475), (1.4690, 1.472)]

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
        
    im = ax[i+2].imshow(intensity, extent=[kParam[0], kParam[1], eParam[0], eParam[1]], aspect='auto', origin='lower', cmap='Spectral')
    ax[i+2].set_xticks((np.linspace(kParam[0], kParam[1], 3)))

    
    # Add zoom box to the second set of subplots
    if i == 0:
        rect = Rectangle((kParams[1][0], eParams[1][0]), kParams[1][1] - kParams[1][0],
                             eParams[1][1] - eParams[1][0], linewidth=1, edgecolor='black', facecolor='none',
                             linestyle='--')
        ax[i+2].add_patch(rect)
        
    # Add zoom box to the second set of subplots
    if i == 2:
        rect = Rectangle((kParams2[1][0], eParams2[1][0]), kParams2[1][1] - kParams2[1][0],
                             eParams2[1][1] - eParams2[1][0], linewidth=1, edgecolor='black', facecolor='none',
                             linestyle='--')
        ax[i+2].add_patch(rect)
    ax[i+2].set_xticks((np.linspace(kParam[0], kParam[1], 3)))

    
ax[2].set_title(f"Linewidths * {factor1}", fontweight='bold')
ax[3].set_title("Zoomed in on end of C", fontweight='bold')

ax[4].set_title(f"Coupling * {factor2}", fontweight='bold')
ax[5].set_title("Zoomed in on end of E", fontweight='bold')

eParams = [(2.135, 2.185)]
kParams = [(1.463,1.475)]
kParam = kParams[0]
eParam = eParams[0]

for i, intensity in enumerate(intensities3[1:]):
    im = ax[i+6].imshow(intensity, extent=[kParam[0], kParam[1], EParam[0], EParam[1]], aspect='auto', origin='lower', cmap='Spectral')
    ax[i+6].set_title(f'$Γ_c$ = experimental*{C[i+1]}', fontweight='bold')
    ax[i+6].set_xlabel('k (μm)')
    ax[i+6].set_xticks((np.linspace(kParam[0], kParam[1], 3)))

# Annotate each subplot with the corresponding letter of the alphabet
letters = ['A','B','C','D','E','F','G', 'H','I']
for i, a in enumerate(ax.flat):
    a.annotate(letters[i], xy=(0, 1), xycoords='axes fraction', fontsize=16,
                xytext=(5, -5), textcoords='offset points', ha='left', va='top', color="white", fontweight='bold')

ax[0].set_ylabel('Energy (eV)')
ax[3].set_ylabel('Energy (eV)')
ax[6].set_ylabel('Energy (eV)')

    
plt.subplots_adjust(wspace=0.275, hspace=0.5, top=0.9)    
fig.colorbar(im, ax=ax)
