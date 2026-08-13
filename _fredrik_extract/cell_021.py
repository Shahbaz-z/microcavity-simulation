# n = 3 area
A = areas[1]

# Starting point of peak
start = valleys[0]
Estart = energyR[start]
Sstart = spectrumR[start]
Lstart = 1239.84193/ Estart # Wavelength (nm)

# Peak point
peak = peaks[1]
Epeak = energyR[peak]
Speak = spectrumR[peak]
Lpeak = 1239.84193/ Epeak # Wavelength (nm)

# Cu2O absorption data
lambda_axis = np.linspace(570, 580, 100000) 
ActLayer_data = (np.loadtxt('Data/TMM/Cu2O_nkvsnm_1.dat'))
nc = 3 + 1 * np.interp(np.flip(lambda_axis), np.flip(ActLayer_data[:, 0]), 
                      ActLayer_data[:, 1]) - 1j * np.interp(np.flip(lambda_axis), np.flip(ActLayer_data[:, 0]), 
                                                             np.flip(ActLayer_data[:, 2]))

# Closest index in lambda axis to valley wavelength
Vindex = min(range(len(lambda_axis)), key=lambda i: abs(lambda_axis[i]-Lstart))

# Closest index in lambda axis to peak wavelength
Pindex = min(range(len(lambda_axis)), key=lambda i: abs(lambda_axis[i]-Lpeak))

# Refractive index of Cu2O at that wavelength
Vrefr = nc[Vindex]
Prefr = nc[Pindex]

print(f"{Vrefr**2:.3f}")

# Difference
refr = Vrefr-Prefr
epsi = refr**2

# Determining the scaling
Cn = widths[1]*(epsi-Vrefr)/2
C = np.abs(Cn)
scaling = A/C

print(f"Energy of valley: {Estart}")
print(f"Wavelength of valley: {Lstart}")
print(f"Refractive index at valley: {Vrefr}")
print(f"Energy of peak: {Epeak}")
print(f"Wavelength of peak: {Lpeak}")
print(f"Refractive index at peak: {Prefr}")
print("\n")

print(f"The difference in refr is: {refr:.3f}")
print(f"Δε is {epsi:.2e}")
print("\n")

print(f"The scaling is thus {scaling:.3f}")