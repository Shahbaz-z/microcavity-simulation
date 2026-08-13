# Cavity energy
def Ec(k, gamma_c):
    return k**2 - 1j * gamma_c

# Exciton energy
def Ex(k, gamma_x, detuning):
    return detuning - 1j * gamma_x

# 12 x 12 Ham, diag = Ec, Ex1, Ex2, ..., -g in rest of column 0 and row 0
def Ham(k, G, C, X, D):
    
    # Setting diagonals for hamiltonian
    diags = [Ec(k, C)]
    for x, d in zip(X, D):
        diags.append(Ex(k, x, d))
    
    # Setting hamiltonian values
    out = np.identity(1+len(X), dtype="complex")
    for i in range(len(out[:, 0])):
        for j in range(len(out[0, :])):
            if i == j:
                out[i, j] = diags[i]
            elif i == 0:
                out[i, j] = -G[j-1]
            elif j == 0 and i != j:
                out[i, j] = -G[i-1]
                 
    return out

# Real eigenvalues
def E0(k, G, C, X, D):
    eigenvalues, _ = eigh(Ham(k, G, C, X, D))
    return np.real(eigenvalues)

# Imaginary eigenvalues
def gamma(k, G, C, X, D):
    eigenvalues, _ = eig(Ham(k, G, C, X, D))
    return np.imag(eigenvalues)

# Constants
gamma_c = 7.418957635740853e-05#0.003 FROM TMM CALCULATIONS

# Experimental constant 
#Linewidhs
X =  widths[:-3]+manualWs
# Energies
D = energyR[peaks]
# Oscilator strengths
G = areas
G = [x/scaling for x in G]


# colors
blue = (0, 0, 1)  # RGB value for blue
orange = (1, 0, 0)  # RGB value for orange

# Create a gradient colormap from blue to orange
cmap = LinearSegmentedColormap.from_list('blue_to_orange', [blue, orange])

# Generate 12 equally spaced points along the colormap
colors = [cmap(i / 11) for i in range(12)]

colors = ['#1f77b4', '#ff7f0e', '#2ca02c', '#d62728', '#9467bd', '#8c564b',
          '#e377c2', '#7f7f7f', '#bcbd22', '#17becf', '#aec7e8', '#ffbb78']

# Range of k values
k_values = [np.linspace(-3,3,10000), np.linspace(1.463, 1.475, 10000)]

# Plot results
fig, ax = plt.subplots(1,2, figsize=(12, 5))
fig.suptitle('Cavity, exciton, and polariton energies')

for l,ks in enumerate(k_values):
    # Calculate eigenvalues for each k value
    Es = []
    for k in ks:
        E = E0(k, G, gamma_c, X, D)
        Es.append(E)

    for i in range(len(Es[0])):
            if i == 0 and l == 0:
                ax[l].plot(ks, [E[i] for E in Es], label = "Lowest polariton", color=colors[i])
            elif i == 11 and l == 0:
                ax[l].plot(ks, [E[i] for E in Es], label = "Highest polariton", color=colors[i])
            elif i > 0 and l == 0:
                ax[l].plot(ks, [E[i] for E in Es], color=colors[i])
            if l == 1:
                ax[l].plot(ks, [E[i] for E in Es], color=colors[i], label = f"Pol {i+1}")
                
                if i < 4:
                    # Annotate the start of each line
                    plt.annotate(f'n = {i+2}', xy=(ks[0], D[i]), xytext=(ks[0], D[i]-0.001),
                    fontsize=8, ha='left', va='center')

            if i != 11 and l == 1:
                ax[l].plot(ks, [D[i]]*len(ks), linestyle="--", color="gray")
                
    if l == 0:
        ax[l].plot(ks, np.real(Ec(ks, gamma_c)), label='Cavity energy', linestyle=':', color='gray')
        ax[l].set_ylabel('E (eV)')
    if l == 1:
        ax[l].plot(ks, np.real(Ec(ks, gamma_c)), linestyle=':', color='gray')
    ax[l].set_xlabel('k (μm)')
    ax[l].grid(True)
    ax[0].legend()