%matplotlib widget
import numpy as np
from scipy.optimize import curve_fit
from scipy.signal import find_peaks
import matplotlib.pyplot as plt
import matplotlib.ticker as tck
from IPython.display import clear_output
from numpy.linalg import eigh
from numpy.linalg import eig
from tqdm import tqdm
# trnasmission through an interface

def intrftrn(thetari, ni, nj):
    thetarj = np.arcsin((ni) * np.sin(thetari) / (nj))  # using Snell's law for the next medium
    
    # for TE polarization or s polarized or E-field prep. to plane of incidence
    r_ij = ((ni * np.cos(thetari) - nj * np.cos(thetarj)) / (ni * np.cos(thetari) + nj * np.cos(thetarj)))
    t_ij = (2 * ni * np.cos(thetari) / (nj * np.cos(thetarj) + ni * np.cos(thetari)))
    
    T_ij = 1 / t_ij * np.array([[1, r_ij], [r_ij, 1]], dtype="complex")  # Transfer matrix
    
    return thetarj, T_ij

# transmission through a medium
def medtrn(thetarj, nj, d_j, lambda_0):
    phi_j = 2 * np.pi * nj * d_j * np.cos(thetarj) / lambda_0  # calculating phase difference
    
    T_j = np.array([[np.exp(1j * phi_j), 0], [0, np.exp(-1j * phi_j)]], dtype="complex")  # Transfer matrix
    
    return T_j

def cavtrnTE6(theta0, ri, d, lambda_0):
    numinterf = d.shape[0]  # number of thicknesses of intermediate layers
    nummed = ri.shape[0]  # number of layers

    thetar0 = np.deg2rad(theta0)  # angle in radians

    T_p = np.eye(2, dtype="complex")  # first transfer matrix

    for p in range(numinterf):
        thetar1, T_01 = intrftrn(thetar0, ri[p], ri[p + 1])  # transmission from air to first interface
        T_1 = medtrn(thetar1, ri[p + 1], d[p], lambda_0)  # Transmission through medium 1
        thetar0 = thetar1
        T_p =  T_p@T_01@T_1

    thetar1, T_exitint = intrftrn(thetar0, ri[numinterf], ri[numinterf + 1])  # transmission from air to first interface
    T_p = T_p@T_exitint

    T_0N = T_p  # final transfer matrix
    r_0N = T_0N[1, 0] / T_0N[0, 0]  # reflection coeff
    t_0N = 1 / T_0N[0, 0]  # transmisson coeff

    return r_0N, t_0N

def cavtrnTM6(theta0, ri, d, lambda_0):
    numinterf = len(d)  # number of thicknesses of intermediate layers
    nummed = len(ri)  # number of layers

    thetar0 = np.deg2rad(theta0)  # angle in radians

    T_p = np.eye(2, dtype="complex")  # first transfer matrix

    for p in range(numinterf):
        thetar1, T_01 = intrftrn(thetar0, ri[p], ri[p + 1])  # transmission from air to first interface
        T_1 = medtrn(thetar1, ri[p + 1], d[p], lambda_0)  # Transmission through medium 1
        thetar0 = thetar1
        T_p = T_p@T_01@T_1

    thetar1, T_exitint = intrftrn(thetar0, ri[numinterf], ri[numinterf + 1])  # transmission from air to first interface
    T_p = T_p@T_exitint

    T_0N = T_p  # final transfer matrix
    r_0N = T_0N[1, 0] / T_0N[0, 0]  # reflection coeff
    t_0N = 1 / T_0N[0, 0]  # transmisson coeff

    return r_0N, t_0N

def intrftrn(thetari, ni, nj):
    thetarj = np.arcsin((ni) * np.sin(thetari) / (nj))  # using Snell's law for the next medium
    
    # for TM polarization or p polarized or E-field parallel to plane of incidence
    r_ij = ((nj * np.cos(thetari) - ni * np.cos(thetarj)) / (nj * np.cos(thetari) + ni * np.cos(thetarj)))
    t_ij = (2 * ni * np.cos(thetari) / (nj * np.cos(thetari) + ni * np.cos(thetarj)))

    T_ij = 1 / t_ij * np.array([[1, r_ij], [r_ij, 1]], dtype="complex")  # Transfer matrix
    
    return thetarj, T_ij

def medtrn(thetarj, nj, d_j, lambda_0):
    phi_j = 2 * np.pi * nj * d_j * np.cos(thetarj) / lambda_0  # calculating phase difference
    
    T_j = np.array([[np.exp(1j * phi_j), 0], [0, np.exp(-1j * phi_j)]], dtype="complex")  # Transfer matrix
    
    return T_j

%config InlineBackend.figure_format = 'retina'
plt.rcParams['svg.fonttype'] = 'none'
font_size = 20

# Fetching data
data      = np.loadtxt('Data/AbsCoefficient_Data.txt', delimiter=',')
energy    = data[:, 0]
spectrum  = data[:, 1]
spectrum -= 100  # Correction for Fresnel Coeff.

# Phonon absorption profile [√X]
def Phonon(E, c, h, E_n):
    diff = E-E_n
    diff[diff < 0] = 0
    output = c*np.sqrt(diff)
    return output+h

# Flipping the data so it goes left to right
energyR = np.flip(energy)
spectrumR = np.flip(spectrum)
masterFit2 = [[-0.46330487483511545, -0.30920701922350025, -0.2925033671363471, -0.2514081488459684, -0.2845513802891673, -0.27113096936661274, -0.12423925671820012, 0.2591441567194842, 3.095682194399115, -2.3400977468233943, -0.6320836681926992], [0.30174202779882664, 0.13771930523203024, 0.07392542846660023, 0.03792825975855692, 0.023132006616818676, 0.01581510947186072, 0.013185431199106304, 0.007984890613794218, 0.0004872216502796389, 0.07862637664502475, 0.17676321472668183], [1.0002317490777592, 1.000044685614082, 1.0000141511730893, 1.0000169329511468, 1.0000104525614852, 1.000010975892848, 1.0000045539989417, 0.9999877749837047, 0.9999679288206244, 1.0009271258660963, 0.9977096708203321], [0.0028439586067818532, 0.0007258674467351671, 0.00035990101032045395, 0.0002318134343443412, 0.00019541879377823335, 0.0001800183482638966, 0.00018080089146911595, 0.00017554747897633122, 0.00012920540548853735, 8.765143397530647e-06, 0.0066958951447672185], [0.4953347835319395, 584.5072454116013, 1859.5311402846912], 47.25752071539266]

# Finding peaks
peaks, props = find_peaks(spectrumR, 400)
peaks = peaks[:-1] # Index of each peak


# def Phonon(E, c, h, E_n):
# 3 phonon backgrounds
P1 = Phonon(energyR[:-553], masterFit2[-2][0], masterFit2[-1], 2.115) # 2.115 from experimental data
P2 = Phonon(energyR[:-553], masterFit2[-2][1], masterFit2[-1], energyR[peaks[0]])
P3 = Phonon(energyR[:-553], masterFit2[-2][2], masterFit2[-1], energyR[peaks[2]])
P  = P1 + P2 + P3

fig, ax = plt.subplots(figsize=(12,6))

def a(E):
    # Find index of closest matching value
    index = np.abs(energyR[:-553] - E).argmin()
    return P[index]

def a(E):
    # Find index of closest matching value
    #index = np.abs(energyR[:-553] - E).argmin()
    #return P[index]
    
    E = np.array([E])
    
    
    P1 = Phonon(E, masterFit2[-2][0], masterFit2[-1], 2.115) # 2.115 from experimental data
    P2 = Phonon(E, masterFit2[-2][1], masterFit2[-1], energyR[449])
    P3 = Phonon(E, masterFit2[-2][2], masterFit2[-1], energyR[894])
    P  = P1 + P2 + P3
    return P[0]
    
def absorptionCoeff(E):
    lam = 1239.8 / E
    lamCM = lam*10**-7
    
    return a(E)*lamCM/(4*np.pi)


lambdamin = 570.8
lambdamax = 580
lambdastep = 0.05 
lambda_axis = np.linspace(lambdamin, lambdamax, 5000)
energies = [1240/x for x in lambda_axis[:-50]]
k = []
aVals = []
for E in energies:
    aVals.append(a(E))
    k.append(absorptionCoeff(E))

    
plt.plot(energies, k)
ax.set_title("Absorption coefficient k added to refractive index")
ax.set_xlabel("Energy (eV)")
ax.set_ylabel("i")
ax.grid(True)


lambdamin = 571
lambdamax = 580
lambdastep = 0.05 
lambda_axis = np.linspace(lambdamin, lambdamax, 500)
dmin = 95*32 # these were zero but cannot be 
dmax = 97*32
dact = np.linspace(dmin, dmax, 200)

eV = 1240 / lambda_axis

thetamin = 0
thetamax = 0
thetastep = 1
theta_axis = np.linspace(thetamin, thetamax, 1)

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
nc  = [3+0j for n in nc]
nc0 = nc[:]

energies = [1240/x for x in lambda_axis]
energies = np.flip(energies)


for i in range(len(nc)):
    nc[i] = 3+1j*absorptionCoeff(energies[i])


nH4 = nH2
nL5 = nL1
ns = nL1

N_above = 13
N_below = 10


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
ri0 =  np.vstack(DBR(n0, nL1, nH2, nc0, nL5, nH4, N_above, N_below), dtype = complex)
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

tdata0 = np.zeros((len(lambda_axis), len(theta_axis)))
tddata0 = np.zeros((len(lambda_axis), len(dact)))
print(len(dact))
for l in range(1,2):
    for k, dk in tqdm(enumerate(dact)):
        d = np.array(DBR([], dL1, dH2, l*dk, dL1, dH2, N_above, N_below))
        #d = np.array([dL1, dH2, dL1, dH2, dL1, dH2, dL1, dH2, dL1, dH2, dL1, dH2, l*dk, dL1, dH2, dL1, dH2, dL1, dH2, dL1, dH2, dL1, dH2, dL1, dH2])
        #d = np.insert(d, 18, l * dk)
        #print(np.shape(d))
        
        
        
        for i, theta_inp in enumerate(theta_axis):
            #clear_output(wait=True) 
            r_0N = np.zeros(n, dtype = complex)
            t_0N = np.zeros(n, dtype = complex)
            t_0N0 = np.zeros(n, dtype = complex)
            for j in range(n):
                r_0N[j], t_0N[j] = cavtrnTM6(theta_inp, ri[:, j], d, lambda_axis[j])
                _, t_0N0[j] = cavtrnTM6(theta_inp, ri0[:, j], d, lambda_axis[j])
            R_0N = np.abs(r_0N) ** 2
            T_0N = np.abs(t_0N) ** 2
            T_0N0 = np.abs(t_0N0) ** 2

            rdata[:, i] = R_0N
            tdata[:, i] = T_0N
            tdata0[:, i] = T_0N0
        rddata[:, k] = rdata[:, 0]
        tddata[:, k] = tdata[:, 0]
        tddata0[:, k] = tdata0[:, 0]


tddata_trans = tddata[:]
tddata_trans = np.fliplr(tddata_trans)


tddata_trans0 = tddata0[:]
tddata_trans0 = np.fliplr(tddata_trans0)
        

D = dact[:]
L = lambda_axis[:]
    
plt.figure()
plt.pcolormesh(([x-dact[round(len(dact)/2)] for x in dact]), ([1240/x for x in lambda_axis]), (tddata_trans), cmap='magma')  # Transpose tddata here
plt.title('Calculated Trn. spectra at 0°')
plt.xlabel('Thickness change (nm)')
plt.ylabel('Energy (eV)')
plt.colorbar()
plt.show()
