# Energy Quantum defect
def QuantumDefect(n, d, Ry, Eg):
    return Eg - Ry/(n-d)**2

E_g = 2.17208 # from https://www.nature.com/articles/nature13832.pdf  
fit, cov = curve_fit(lambda x, d, Ry, Eg: QuantumDefect(x, d, Ry, Eg), two2twelve, energyR[peaks], maxfev = 200000000)

fig,ax = plt.subplots(2,2, figsize=(10,5), sharex=True)
ax = ax.flatten()

ax[0].scatter(two2twelve, fitRy[1]-energyR[peaks], label="$E_n$", marker="x", color="red")
ax[0].loglog(two2twelve, fitRy[1]-RydE(two2twelve, *fitRy), label=f"${fitRy[1]:.6f}-{fitRy[0]:.5f}/n^2$")
ax[0].legend()
ax[0].set_xticks([])
ax[0].set_ylabel("Energy (eV)")
ax[0].set_title("A: Rydberg energy series")

ax[1].scatter(two2twelve, fit[2]-energyR[peaks], label="$E_n$", marker="x", color="red")
ax[1].loglog(two2twelve, fit[2]-QuantumDefect(two2twelve, *fit), label = f"${fit[2]:.6f}- {fit[1]:.5f}/(n{fit[0]:.3f})^2$")
ax[1].legend()
ax[1].set_xticks(two2twelve)
ax[1].get_xaxis().set_major_formatter(tck.ScalarFormatter())
ax[1].set_ylabel("Energy (eV)")
ax[1].set_title("B: Accounting for quantum defect in peak energy")

ax[2].set_title("C: Linewidths")
ax[2].scatter(two2nine, widths[:-3], label="$\Gamma_n$", marker="x", color="red")
ax[2].scatter([10, 11, 12], manualWs, label="Manual $\Gamma_n$", marker="x", color="green")
ax[2].loglog(two2twelve, ExpRel(two2twelve,-3,fitWidths[0]), label="$1/n^3$")
ax[2].set_ylabel("Linewidth (eV)")
ax[2].set_xlabel("$n = $")


ax[3].set_title("D: Oscilator strengths")
ax[3].scatter(two2twelve, areas, label ="Oscilator strength", color="red", marker="x")
ax[3].loglog(n_data, Pstrength(n_data, a_fit, b_fit), label='$(n^2-1)/n^5$')
ax[3].set_xlabel("$n = $")
ax[3].set_ylabel("Arb. units")


for i, ax in enumerate(ax.flat):
    ax.legend()
    ax.set_xticks(two2twelve)
    ax.get_xaxis().set_major_formatter(tck.ScalarFormatter())
    ax.tick_params(axis='x', labelsize=8)  # Decrease fontsize of x-axis ticks



plt.tight_layout()

