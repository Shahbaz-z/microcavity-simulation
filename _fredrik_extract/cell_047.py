# Defining constants
lambdamin = 570
lambdamax = 580
lambdastep = 0.05
lambda_axis = np.linspace(lambdamin, lambdamax, 300)

dmin = 96*320 # these were zero but cannot be
dmax = 96*320
dact = np.linspace(dmin, dmax, 1)

eV = 1240 / lambda_axis

thetamin = -20
thetamax = 20
thetastep = 1
theta_axis = np.linspace(thetamin, thetamax, 300)

n = len(lambda_axis)
noofangles = len(theta_axis)

n0 = np.ones_like(lambda_axis)

# Load refractive index data
nL_data = np.loadtxt('Data/TMM/SiO2_rfrindxinfo1.dat')
nL1 = np.interp(lambda_axis, nL_data[:, 0] * 1000, nL_data[:, 1])

nH_data = np.loadtxt('Data/TMM/Ta2O5_rfrindxinfo1.dat')
nH2 = np.interp(lambda_axis, nH_data[:, 0] * 1000, nH_data[:, 1])

ActLayer_data = (np.loadtxt('Data/TMM/Cu2O_nkvsnm_1.dat'))


nc = 3 + 1 * np.interp(np.flip(lambda_axis), np.flip(ActLayer_data[:, 0]), 
                      ActLayer_data[:, 1]) - 1j * np.interp(np.flip(lambda_axis), np.flip(ActLayer_data[:, 0]), 
                                                             np.flip(ActLayer_data[:, 2]))

nH4 = nH2
nL5 = nL1
ns = nL1

N_above = 16
N_below = 16


def DBR(n0, aL, aH, mid, bL, bH, N_above, N_below):
    out = []
    if len(n0) != 0:
        out = [n0]
    
    for i in range(N_above):
        out.append(aL)
        out.append(aH)
    #out.pop(len(out)-1) # Sai's change
    out.append(mid)
    out.append(bH)
    for i in range(N_below):
        out.append(bL)
        out.append(bH)
    if len(n0) != 0:
        out.append(n0)
        
    return out

ri = np.vstack(DBR(n0, nL1, nH2, nc, nL5, nH4, N_above, N_below), dtype = complex)
#ri = np.vstack([n0, nL1, nH2, nL1, nH2, nL1, nH2, nL1, nH2, nL1, nH2, nL1, nH2, nc, nL5, nH4, nL5, nH4, nL5, nH4, nL5, nH4, nL5, nH4, nL5, nH4, n0], dtype = complex)

dL1 = 98.9
dH2 = 67.6
dH4 = dH2
dL5 = dL1
ds = 0

lambda_axis = np.flip(lambda_axis)

rdata = np.zeros((len(lambda_axis), len(theta_axis)))
tdata = np.zeros((len(lambda_axis), len(theta_axis)))
rddata = np.zeros((len(lambda_axis), len(dact)))
tddata = np.zeros((len(lambda_axis), len(dact)))
print(len(dact))
for l in range(1,2):
    for k, dk in enumerate(dact):
        d = np.array(DBR([], dL1, dH2, l*dk, dL1, dH2, N_above, N_below))
        #d = np.array([dL1, dH2, dL1, dH2, dL1, dH2, dL1, dH2, dL1, dH2, dL1, dH2, l*dk, dL1, dH2, dL1, dH2, dL1, dH2, dL1, dH2, dL1, dH2, dL1, dH2])
        #d = np.insert(d, 18, l * dk)
        #print(np.shape(d))
        
        
        
        for i, theta_inp in tqdm(enumerate(theta_axis)):
            clear_output(wait=True) 
            r_0N = np.zeros(n, dtype = complex)
            t_0N = np.zeros(n, dtype = complex)
            for j in range(n):
                r_0N[j], t_0N[j] = cavtrnTM6(theta_inp, ri[:, j], d, lambda_axis[j])
            R_0N = np.abs(r_0N) ** 2
            T_0N = np.abs(t_0N) ** 2
            rdata[:, i] = R_0N
            tdata[:, i] = T_0N
        rddata[:, k] = rdata[:, 0]
        tddata[:, k] = tdata[:, 0]


