Q_ns = masterFit2[0]
S_ns = masterFit2[1]
widths = masterFit2[3]
E_g = 2.17208 # from https://www.nature.com/articles/nature13832.pdf  
def ExpRel(x,n,c):
    return c*np.real(np.power(x,n, dtype=complex))
def RydE(x, Ry, Eg):
    return Eg - Ry/np.power(x,2)

# Ranges
two2twelve = list(range(2, len(peaks)+2))
two2nine = list(range(2, len(peaks)-1))

fitEs, covEs         = curve_fit(lambda x, a: ExpRel(x, -2.0, a), two2twelve, E_g-energyR[peaks])
fitRy, covRy             = curve_fit(lambda x, Ry, Eg: RydE(x, Ry, Eg), two2twelve, energyR[peaks])
fitWidths, covWidths =  curve_fit(lambda x, a: ExpRel(x, -3.0, a),two2nine,widths[:-3])
fitCs, covCs         =  curve_fit(lambda x, a: ExpRel(x, -3.0, a),two2nine,S_ns[:-3])
fitAreas, covAreas   =  curve_fit(lambda x, a: ExpRel(x, -3.0, a),two2twelve,areas)
x_values = range(2, 13)  # Range from 2 to 12
y_values = [x_values, [x**2 for x in x_values], [x**3 for x in x_values], [x**4 for x in x_values]]

print(fitRy)
print(covRy)
print(print(np.sqrt(covRy[0,0])))
print(print(np.sqrt(covRy[1,1])))
