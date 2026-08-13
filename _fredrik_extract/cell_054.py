lambdamin = 571
lambdamax = 580
lambdastep = 0.05 
lambda_axis = np.linspace(lambdamin, lambdamax, 5000)
Energies = [1240/x for x in lambda_axis]

# Calculate FWHM for each value in Energies
fwhm_values = []

Energies = np.flip(Energies)

def getFWHM(x,y):
    peak, _ = find_peaks(y)
    peak = peak[0] if len(peak) != 0 else 0
    peak_y = y[peak]
    peak_half = peak_y/2.0
    
    start = 0
    stop  = 0

    for i in range(len(y)-peak):
        plus = y[peak+i]
        if plus <= peak_half:
            stop = peak+i
            break
            
    for i in range(peak):
        minus = y[peak-i]
        if minus <= peak_half:
            start = peak-i
            break
    
    return np.abs(stop-start)*np.abs(x[1]-x[0])


for i,energy in enumerate(dact):
    
    # Extract spectrum at the corresponding index
    spectrum  = tddata_trans[i, :]
        
    fwhm_values.append(getFWHM(energies, spectrum))

def getFWHM(energies, spectrum):
    half_max = np.max(spectrum) / 2
    peak_indices = np.where(spectrum >= half_max)[0]
    if len(peak_indices) < 2:
        return np.nan  # Cannot compute FWHM if there are less than 2 points above half-maximum

    left_index = peak_indices[0]
    right_index = peak_indices[-1]

    left_energy = energies[left_index]
    right_energy = energies[right_index]

    fwhm = right_energy - left_energy
    return fwhm

values = []
fig, ax = plt.subplots(2,1, figsize=(6.5,6), sharex = True)
for i in range(len(tddata_trans[1,:])):
    spectrum = tddata_trans[:,i]
    if i % 2 == 0:
        ax[0].plot(energies, spectrum)
    values.append(getFWHM(energies, spectrum))
    
    
lambdamin = 571
lambdamax = 580
lambdastep = 0.05 
lambda_axis = np.linspace(lambdamin, lambdamax, 200)
Energies = [1240/x for x in lambda_axis]
xData = np.flip(Energies)[21:-15]


ax[1].scatter(xData, values[21:-15], color="red", marker="x", label="Linewidths")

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
ax[0].set_title("Cross sections at each energy")
ax[0].set_ylabel("Transmitted intensity")
ax[1].set_title("Cavity linewidth at each energy")
ax[1].plot(xData, fit_values, label='Fitted phonon background', linestyle='--')
ax[1].set_xlabel("Energy (eV)")
ax[1].set_ylabel("Cavity linewidth (eV)")
ax[1].legend()
