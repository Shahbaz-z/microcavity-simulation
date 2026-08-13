
# def Phonon(E, c, h, E_n):
# 3 phonon backgrounds
P1 = Phonon(energyR[:-553], masterFit2[-2][0], masterFit2[-1], 2.115) # 2.115 from experimental data
P2 = Phonon(energyR[:-553], masterFit2[-2][1]*1.1, masterFit2[-1], energyR[peaks[0]])
P3 = Phonon(energyR[:-553], masterFit2[-2][2]*1.3, masterFit2[-1], energyR[peaks[2]])

two2twelve = np.array(range(2,13))
# Making an array starting with 0, and then having all the other valley indices
valleyPoints = [0]
for v in valleys:
    valleyPoints.append(v)

areas = []
for i in range(len(valleyPoints)-1):
    valley = valleyPoints[i]
    if i < len(valleyPoints)-1:
         nextValley = valleyPoints[i+1]
    else:
        nextValley = 1034
        
    print(f"{valley} : {nextValley} - {nextValley-valley}")
    peak = spectrumR[valley:nextValley]
    back = P1+P2+P3
    back = back[valley:nextValley]
    diff = peak-back
    area = np.sum(diff)
    areas.append(area)
    
# Define the function to fit
def Pstrength(n, a, b):
    return a*(n**2 - 1) / (n**5) + b

# Generate the data for n from 1 to 11
n_data = np.arange(2, 13)


# Define the function to fit
def Splitting(n,a,b):
    return ((n**2 - 1) / n**5)*a

# Perform the curve fit
popt, pcov = curve_fit(lambda x, a, b: Splitting(x,a,b), np.array(two2twelve), areas)

## Fit the data to the function
#popt, pcov = curve_fit(Pstrength, n_data, areas, maxfev = 2000000)

# Extract the optimized parameters
a_fit, b_fit = popt

fig, ax = plt.subplots(1, 2, figsize = (12,6))
fig.suptitle("Valley points and area between each valley subtracting phonon")

print(len(areas))
print(len(n_data))

ax[0].plot(energyR[:-553], spectrumR[:-553], label = "Data")
ax[0].scatter(energyR[valleyPoints], spectrumR[valleyPoints], label = "Valley points")
ax[0].legend()
# Plot the original data and the fitted curve
ax[1].scatter(n_data, areas, label='Areas')
ax[1].loglog(n_data, Pstrength(n_data, a_fit, b_fit), color='red', label='Fitted Curve')
ax[1].set_xlabel('n')
ax[1].set_ylabel('Area')
ax[1].set_title('Fitting Areas to $(n^2 - 1) / n^5$')
ax[1].legend()

print(n_data)