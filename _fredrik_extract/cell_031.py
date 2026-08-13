# Define the function to fit
def Splitting(n,a,b):
    return ((n**2 - 1) / n**5)*a

two2twelve = np.arange(2,13)
gamma_c = 7.418957635740853e-05#0.003 FROM TMM CALCULATIONS


# Perform the curve fit
popt, pcov = curve_fit(lambda x, a, b: Splitting(x,a,b), np.array(two2twelve), splittings)

# Extract the optimized parameter(s)
a_opt = popt[0]

G_norm = G[:]
G_norm = [g*(splittings[0]/G[0]) for g in G_norm]

fig, ax = plt.subplots(figsize = (6,4))
plt.scatter(two2twelve, splittings, label="Splittings", marker="x", color="tab:orange", alpha=1, s=100)
plt.scatter(two2twelve, G_norm, label="Normalized oscillator strengths", marker="o", color="green", alpha=0.5, s=50)
plt.scatter(two2twelve, np.abs([(gamma_c-x) for x in X]), label="$|\Gamma_{cav} - \Gamma_{exc}|$", marker="X", color="red", alpha=0.5, s=50)

plt.loglog(two2twelve, Splitting(np.array(two2twelve), popt[0], popt[1]), label ="$∝ (n^2-1)/n^5$", color="gray", linestyle = "--")

for i in range(11):
    Hop = Hopfield(k_intersections[i], G, gamma_c, X, D, 0)
    Hop = np.sort(Hop)
    UP = Hop[-1]
    LP = Hop[-2]
    plt.scatter(i+2, (UP*gamma_c+LP*gamma_c+UP*X[i]+LP*X[i]), color="black", marker="X")
    if i == 0:
        plt.scatter(i+2, (UP*gamma_c+LP*gamma_c+UP*X[i]+LP*X[i]), color="black", marker="X", label="$|\Gamma_{LP}| + |\Gamma_{UP}|$")

ax.set_ylabel("Energ|y (eV)")
ax.set_xlabel("n = ")
ax.set_xticks(two2twelve)
ax.get_xaxis().set_major_formatter(tck.ScalarFormatter())
plt.legend()
ax.set_title("Energy splittings for compared to linewidth limitations")