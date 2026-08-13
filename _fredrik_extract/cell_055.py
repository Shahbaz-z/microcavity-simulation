fig, ax = plt.subplots(4,1, figsize=(7,14))
ax = ax.flatten()

ax[0].pcolormesh(([x-dact[round(len(D)/2)] for x in D]), ([1240/x for x in L]), (tddata_trans), cmap='magma')  # Transpose tddata here
ax[0].set_title('Transmission spectra for phonon only')
ax[0].set_xlabel('Thickness change (nm)')
ax[0].set_ylabel('Energy (eV)')
ax[0].annotate('A', xy=(0.05, 0.85), xycoords='axes fraction', fontsize=20, weight='bold', color="white")


values = []
for i in range(len(tddata_trans[1,:])):
    spectrum = tddata_trans[:,i]
    if i % 2 == 0:
        ax[1].plot(energies, spectrum)
    values.append(getFWHM(energies, spectrum))
    
    
lambdamin = 571
lambdamax = 580
lambdastep = 0.05 
lambda_axis = np.linspace(lambdamin, lambdamax, 200)
Energies = [1240/x for x in lambda_axis]
xData = np.flip(Energies)[21:-15]

ax[2].scatter(xData, values[21:-15], color="red", marker="x", label="Linewidths")

yData=[]
for x in xData:
    yData.append(absorptionCoeff(x))


def linear_model(x, m, c):
    a = []
    for val in x:
        a.append(absorptionCoeff(val))
    return [val*m for val in a] + c




popt, _ = curve_fit(linear_model, xData, values[21:-15])
fit_values = linear_model(xData, *popt)

# Plot the fit
ax[1].set_title("Cross sections at each energy")
ax[1].set_ylabel("Transmitted intensity")
ax[1].annotate('B', xy=(0.9, 0.85), xycoords='axes fraction', fontsize=20, weight='bold', color="black")
ax[2].set_title("Cavity linewidth at each energy")
ax[2].plot(xData, fit_values, label='Fitted phonon background', linestyle='--')
ax[2].set_xlabel("Energy (eV)")
ax[2].set_ylabel("Cavity linewidth (eV)")
ax[2].legend()
ax[2].annotate('C', xy=(0.85, 0.05), xycoords='axes fraction', fontsize=20, weight='bold', color="black")



ax[3].imshow(total_intensity2, extent=[kParam[0], kParam[1], EParam[0], EParam[1]], aspect='auto', origin='lower', cmap='Spectral')
ax[3].set_xlabel('k (μm)')
ax[3].set_ylabel('Energy (eV)')
ax[3].set_title('Total Intensity with variable $Γ_c$')
ax[3].annotate('D', xy=(0.05, 0.85), xycoords='axes fraction', fontsize=20, weight='bold', color="white")
plt.subplots_adjust(wspace=0.2, hspace=0.35, top=0.96)    

print(popt)
