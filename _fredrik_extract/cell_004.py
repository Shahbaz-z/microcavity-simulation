%config InlineBackend.figure_format = 'retina'
plt.rcParams['svg.fonttype'] = 'none'
font_size = 20

# Fetching data
data      = np.loadtxt('Data/Data/AbsCoefficient_Data.txt', delimiter=',')
energy    = data[:, 0]
spectrum  = data[:, 1]
spectrum -= 100  # Correction for Fresnel Coeff.

# Fano absorption profile [LORENTZIAN]
def Fano(E, Q, scaler, translation, E_n, lineWidth):
    delta_N = (E-E_n*translation)
    return scaler*(lineWidth/2+2*Q*delta_N)/((lineWidth/2)**2+delta_N**2)

# Phonon absorption profile [√X]
def Phonon(E, c, h, E_n):
    diff = E-E_n
    diff[diff < 0] = 0
    output = c*np.sqrt(diff)
    return output+h

# Flipping the data so it goes left to right
energyR = np.flip(energy)
spectrumR = np.flip(spectrum)

# Finding peaks
peaks, props = find_peaks(spectrumR, 400)
peaks = peaks[:-1] # Index of each peak

# Finding valleys
valleys = []
for i in range(len(peaks)):
    valleys.append(list(spectrumR).index(np.min(spectrumR[peaks[i]:])))