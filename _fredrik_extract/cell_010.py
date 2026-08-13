# Manual parameters to determine
manualQs = []
manualSs = []

# Manual paramters determined by eye
lastPeaks = [(1019,1025),(1024,1030),(1029,1033)]
manualWs = [0.0001063119445761096, 7.102452868457121e-05, 7.080551850036088e-05]
manualWs = [7.078471993038349e-05, 7.102452868457121e-05, 7.080551850036088e-05]

def line(x, x1, x2, y1, y2):
    # y = ax + b
    a = (y2 - y1) / (x2 - x1)
    b = y1 - a * x1
    return a * x + b

def plot_straight_lines(spectrumR, energyR, valleys, ax):
    def line(x, x1, x2, y1, y2):
        # y = ax + b
        a = (y2 - y1) / (x2 - x1)
        b = y1 - a * x1
        return a * x + b

    spectrumR2 = [a for a in spectrumR]
    
    # Define the indices for the lines
    index_ranges = [(1019, valleys[-3]+1), (valleys[-3], valleys[-2]+1), (valleys[-2], valleys[-1]+1)]

    # Plot the straight lines
    for start, end in index_ranges:
        ax.plot(energyR[start:end], line(energyR[start:end], energyR[start], energyR[end], spectrumR[start], spectrumR[end]), 'r--')
        ax.scatter(energyR[start:end], spectrumR[start:end])
        spectrumR2[start:end] = spectrumR[start:end]-line(energyR[start:end], energyR[start], energyR[end], spectrumR[start], spectrumR[end])
    return spectrumR2


extra = 5


fig, ax = plt.subplots(figsize = (6,4))
spectrumR2 = plot_straight_lines(spectrumR, energyR, valleys, ax)


fig, ax = plt.subplots(figsize=(6, 4))

m = 0

fig.suptitle("Fano profile for last 3 peaks")
for i,p in enumerate(lastPeaks):
    
    bounds = ([np.NINF]*5 , [np.inf]*5)
    bounds[1][3] = 0.00014
    p0 = [1,1,1,0.000091,1]
    #0.00022364808522019845
    # Fano(E, Q, scaler, translation, E_n, lineWidth):
    if i == 0 or i == 1:
        fit, cov = curve_fit(lambda x, Q, s, t, w, h: Fano(x, Q, s, t, energyR[peaks[i+8]], w)+h, energyR[p[0]:p[1]], spectrumR2[p[0]:p[1]], maxfev = 1000000, p0=p0, bounds=bounds)
        
        y =  Fano(energyR[p[0]-extra:p[1]+extra], fit[0], fit[1], fit[2], energyR[peaks[i+8]], fit[3])+fit[4]
        if i == 0:
            m = min(y)
        
        ax.plot(energyR[p[0]-extra:p[1]+extra], 
               y+np.abs(m), label=f"$n = {i+10}$ Fano profile", linestyle="--")
        manualWs[i] = fit[3]

    else:
        fit, cov = curve_fit(lambda x, Q, s, t, h: Fano(x, Q, s, t, energyR[peaks[i+8]], manualWs[i])+h, energyR[p[0]:p[1]], spectrumR2[p[0]:p[1]], maxfev = 1000000)
        ax.plot(energyR[p[0]-extra:p[1]+extra], Fano(energyR[p[0]-extra:p[1]+extra], fit[0], fit[1], fit[2], energyR[peaks[i+8]], manualWs[i])+np.abs(m)+fit[3], label=f"$n = {i+10}$ Fano profile", linestyle="--")
        
    ax.scatter(energyR[p[0]:p[1]], spectrumR2[p[0]:p[1]]+np.abs(m), label =f"$n = {i+10}$ Data", marker="x")
    manualQs.append(fit[0])
    manualSs.append(fit[1])
    
ax.legend(fontsize=12, bbox_to_anchor=(0.5, -0.2), loc='upper center', ncol=2)
plt.tight_layout()
plt.subplots_adjust(left=0.1, top = 0.85, bottom = 0.4)
ax.set_xticks(plt.xticks()[0][::2])
ax.set_yticks([0,10,20,30,40])
ax.set_xlabel("Energy (eV)", fontsize=12)
ax.set_ylabel("Norm. absorption coefficient ($1/cm$)",  fontsize=12)
