# Q - shape
# S - scaling
# t - translations
# Γ - widths
# C - backgrounds
# h - h0 

masterFit2 = [[-0.3515811046388097, # Q
             -0.3030814280028518, 
             -0.22436952199744337, 
             -0.24773032726049987, 
             -0.30388293542970435, 
             -0.27718488459975515, 
             -0.09374203076966336, 
             0.339189622788944, 
             3.122769021037774, 
             -2.3427904405614535, 
             -1.0693242769638183],
             
             [0.32734474884886183, # S
             0.13923599131687941, 
             0.07281172077057994, 
             0.038825190568024276, 
             0.022623313495228295, 
             0.014965296080919756, 
             0.012031885695466881, 
             0.006003761921925143, 
             0.00039033199394252697,
             0.14033557415832337, 
             0.0860150992205259],
             
             [1.0001964289579262,  # Translation
             1.0000435385958142, 
             1.0000094280036542, 
             1.0000166923984584, 
             1.0000114303229657, 
             1.0000111535946636, 
             1.0000028766946911, 
             0.9999848219201372, 
             0.9999693399112902, 
             1.0014519985047585, 
             0.9978739483300691], 
             
             [0.0029296033247892105, #Linewidth
             0.0007293884820310447, 
             0.00035488019235617235, 
             0.00023546746417424226, 
             0.0001946539901177581, 
             0.00017403800075271568, 
             0.00017087203168998755, 
             0.0001562708300445982, 
             0.00011673837877347739, 
             1.5922160537134992e-05, 
             0.004643431277388973],
             
             [0.49887903781411147, # Phonon scaling
             573.6693657556287, 
             1855.11129387099], 
             
             [47.15129292494508]]

end = 570
fig,ax = plt.subplots(1,2, figsize=(10, 5))
fig.suptitle("Curve fit and experimental data of absorption spectrum")
ax[0].plot(energyR[:-553], spectrumR[:-553], label="Data")
ax[0].plot(energyR[:-end], Master(energyR[:-end], energyR[peaks], [0, energyR[valleys[0]], energyR[valleys[2]]],
                               *masterFit2), label="Fit")
ax[0].plot(energyR[:-end], spectrumR[:-end] - Master(energyR[:-end], energyR[peaks], [0, energyR[valleys[0]], energyR[valleys[2]]],
                               *masterFit2), label="Residual", linestyle =":")
start = 1000
ax[1].scatter(energyR[start:-553], spectrumR[start:-553], label="Data")
ax[1].plot(energyR[start:-end], Master(energyR[start:-end], energyR[peaks], [0, energyR[valleys[0]], energyR[valleys[2]]],
                               *masterFit2), color="tab:orange")
ax[1].annotate('Zoomed in on last 5 peaks', xy=(1, 0), xycoords='axes fraction', xytext=(-10, 10), textcoords='offset points', ha='right', va='bottom')

# Annotate peaks
xy = [(0, 30), (0, 40), (0, 50)]

for i, peak_idx in enumerate(peaks[-3:]):
    plt.annotate(f'n = {i + 10}', (energyR[peak_idx], spectrumR[peak_idx]), textcoords="offset points", xytext=xy[i], ha='center', arrowprops=dict(arrowstyle="->", connectionstyle="arc3"))
    #plt.annotate(f'n = {i + 10}', (energyR[peak_idx], spectrumR[peak_idx]), textcoords="offset points", xytext=(0,5+(i*8)), ha='center')


ax[0].set_xlabel("Energy (eV)")
ax[0].set_ylabel("Absorption coefficient ($1/cm$)")
ax[1].set_xlabel("Energy (eV)")
ax[1].set_ylabel("Absorption coefficient ($1/cm$)")
ax[1].set_xticks(ax[1].get_xticks()[::2])

ax[0].legend()
ax[1].legend()
plt.tight_layout()
plt.subplots_adjust(wspace=0.2, hspace=0)


