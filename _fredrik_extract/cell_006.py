from IPython.display import clear_output
masterFit2 =  []

def Master(E, E_ns, E_bs, Qs, Ss, Ts,  Γs, Cs, h0):
    
    
    masterFit2 = [*Qs, *Ss, *Ts, *Γs, *Cs, h0]
    clear_output(wait=True)
    print(masterFit2)
    sumPeaks = np.zeros(len(E))
    
    for i in range(len(E_ns)):
        E_n = E_ns[i]
        Q = Qs[i]
        Γ = Γs[i]
        s = Ss[i]
        t = Ts[i]
        sumPeaks += Fano(E, Q, s, t, E_n, Γ)
    
    sumPhon = np.zeros(len(E))
    for i in range(len(E_bs)):
        E_b = E_bs[i]
        c = Cs[i]
        sumPeaks += Phonon(E, c, h0, E_b)
    return sumPeaks + sumPhon

b = ([np.NINF]*48, [np.inf]*48)
b[0][-4:-1] = [0,0,0]


guess = [-0.46325779435939973, -0.30924789244990397, -0.2924886260356818, -0.2513848066354517, -0.28427149303411503, -0.27103746873164386, -0.12478135049741794, 0.2577495365047902, 3.087439313810274, -2.340063442077149, -0.6236933574709753, 0.30181007743679933, 0.13772266237725564, 0.07393931556212606, 0.03791919952963015, 0.02314034069436723, 0.015829904293650547, 0.013207345074723636, 0.008028154492379732, 0.0004911078975545184, 0.0775989996613211, 0.17842937233032907, 1.0002316889115006, 1.000044693671246, 1.000014149809435, 1.0000169311710378, 1.0000104381148707, 1.000010973453564, 1.000004584010458, 0.9999878321011558, 0.9999679124022053, 1.0009143793752113, 0.9977057520657785, 0.002844077894710434, 0.0007259020720680305, 0.00035994544263489415, 0.00023176542392245298, 0.00019543722015703756, 0.000180122512070042, 0.00018098442666410967, 0.00017593016698887483, 0.00012956014528625384, -8.726018703609294e-05, 0.006709046095180002, 0.49572166849964566, 585.6870248217446, 1860.1704273562152, 47.30954131922511]

masterFit, masterCov = curve_fit((lambda x, Q2, Q3, Q4, Q5, Q6, Q7, Q8, Q9, Q10, Q11, Q12,
                                  S2, S3, S4, S5, S6, S7, S8, S9, S10, S11, S12,
                                  T2, T3, T4, T5, T6, T7, T8, T9, T10, T11, T12,
                                  Γ2, Γ3, Γ4, Γ5, Γ6, Γ7, Γ8, Γ9, Γ10, Γ11, Γ12,
                                  C1, C2, C3, h0: Master(x, energyR[peaks], 
                                                            [2.115, energyR[valleys[0]], energyR[valleys[2]]],
                                                            [Q2, Q3, Q4, Q5, Q6, Q7, Q8, Q9, Q10, Q11, Q12], 
                                                            [S2, S3, S4, S5, S6, S7, S8, S9, S10, S11, S12],
                                                            [T2, T3, T4, T5, T6, T7, T8, T9, T10, T11, T12],
                                                            [Γ2, Γ3, Γ4, Γ5, Γ6, Γ7, Γ8, Γ9, Γ10, Γ11, Γ12], 
                                                            [C1, C2, C3], h0)),
                                  energyR[:-567], spectrumR[:-567], maxfev = 2, 
                                 p0 = guess, bounds=b)

for i in range(len(bounds_tuple[0])):
    print(coeff[i]+f" p0 =  {p0Guess[i]:.3e} lower = {bounds_tuple[0][i]:.3e} upper = {bounds_tuple[1][i]:.3e} fit = {masterFit[i]:.3e}")



fig,ax = plt.subplots(figsize=(10, 6))
plt.plot(energyR[:-553], spectrumR[:-553])
plt.plot(energyR[:-553], Master(energyR[:-553], energyR[peaks], [2.115, energyR[peaks[0]], energyR[peaks[2]]],
                               masterFit[0:11], masterFit[11:22], masterFit[22:33], masterFit[33:44], masterFit[44:47], masterFit[47]))