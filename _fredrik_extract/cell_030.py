def EcS(k, gamma_c):
    return k**2 - 1j * gamma_c

# Exciton energy
def ExS(k, gamma_x, detuning):
    return detuning - 1j * gamma_x

# 12 x 12 Ham, diag = Ec, Ex1, Ex2, ..., -g in rest of column 0 and row 0
def HamS(k, g, gamma_c, gamma_x, detuning):
    
    out = np.identity(2, dtype="complex")
    out[0,0] = Ec(k, gamma_c)
    out[1,1] = Ex(k,gamma_x,detuning)
    out[1,0] = -g
    out[0,1] = -g
                 
    return out

# Real eigenvalues
def E0S(k, G, C, X, D):
    eigenvalues, _ = eigh(HamS(k, G, C, X, D))
    return np.real(eigenvalues)

# Imaginary eigenvalues
def gammaS(k, G, C, X, D):
    eigenvalues, _ = eig(Ham(k, G, C, X, D))
    return np.imag(eigenvalues)
# Range of k values
factor = 0.005

# Plot results
fig, ax = plt.subplots(2, 6, figsize=(12, 6))
fig.suptitle('Splitings')
plt.tick_params(axis='both', which='major', labelsize=8)

ax = ax.flatten()

k_intersections = []
splittings = []

for i, a in tqdm(enumerate(ax[:-1])):
    
    factor = factor
    # k values around splitting point
    ks = np.linspace(D[i]**0.5-factor, D[i]**0.5+factor, 1000)
    factor = factor/1.6
    
    exciton = [D[i]]*len(ks)
    cavity = np.real(Ec(ks, gamma_c))
    
    a.plot(ks, cavity, label='Cavity energy', linestyle='--', color='red')
    a.plot(ks, exciton, label="Exciton", linestyle ="--", color ="blue")
    
    closest_i = Closest_index(D[i], cavity)
    closest_k = ks[closest_i]
    a.scatter(closest_k, D[i], marker="x", color="black")
    k_intersections.append(closest_k)
    
    # Calculate eigenvalues for each k value
    Es = []
    
    for k in ks:
        E = E0S(k, G[i], gamma_c, X[i], D[i])
        Es.append(E)
    
    upperPolariton = [E[1] for E in Es]
    lowerPolariton = [E[0] for E in Es]
    
    splittings.append(upperPolariton[closest_i]-lowerPolariton[closest_i])
    
    a.plot(ks, upperPolariton, label='Upper polariton', color='darkred')
    a.plot(ks, lowerPolariton, label="Lower polariton", color ="darkblue")

    
    a.set_xticks([])
    
    a.grid(True)
    if i < 6:
        a.set_xlabel("k (μm)")
    if i==0 or i == 6:
        a.set_ylabel('Energy (eV)')

ax[11].plot(range(1,12), splittings, label="Splittings")
ax[11].set_xlabel("n")
ax[11].set_xticks(range(1,12))

# Legend for cavity energy and exciton
legend_cavity = plt.Line2D([0], [0], linestyle='--', color='red', label='Cavity energy')
legend_exciton = plt.Line2D([0], [0], linestyle='--', color='blue', label='Exciton')

# Legend for upper and lower polaritons
legend_upper_polariton = plt.Line2D([0], [0], color='darkred', label='Upper polariton')
legend_lower_polariton = plt.Line2D([0], [0], color='darkblue', label='Lower polariton')
legend_splittings = plt.Line2D([0], [0], color='tab:blue', label='Splittings')

# Combine both legends
plt.figlegend(handles=[legend_cavity, legend_exciton, legend_upper_polariton, legend_lower_polariton, legend_splittings], 
              loc='lower center', ncol=4)

plt.tight_layout(rect=[0, 0, .3, 1.2])
plt.subplots_adjust(top=0.92)