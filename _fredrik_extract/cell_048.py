from datetime import datetime
import os

# datetime object containing current date and time
now = datetime.now()
 
# dd/mm/YY H:M:S
dt_string = now.strftime("%d-%m-%Y--%H-%M-%S")

dataID = dt_string # unique ID
newDir = "Data/TMM/"+dt_string
os.makedirs(newDir)

# Saving data
np.savetxt(newDir+'/TRefldata.dat', rdata, delimiter='\t')
np.savetxt(newDir+'/Transmdata.dat', tdata, delimiter='\t')
np.savetxt(newDir+'/Reflddata.dat', rddata, delimiter='\t')
np.savetxt(newDir+'/Transmddata.dat', tddata, delimiter='\t')
np.savetxt(newDir+'/thicknessaxis.dat', dact, delimiter='\t')

# plotting data
import matplotlib.pyplot as plt

tdata_trans = tdata[:]
tdata_trans = (tdata_trans)

fig, ax = plt.subplots(2,1,figsize=(7,10), sharey=True)

# Plotting figures
ax[0].pcolormesh(theta_axis, [1240/x for x in lambda_axis], tdata_trans, cmap='magma')
ax[0].set_title('Calculated Trn. spectra at varying angle')
ax[0].set_xlabel('Angle $(^o)$')
ax[0].set_ylabel('Energy (eV)')

plt.figure()
plt.pcolormesh(theta_axis, [1240/x for x in np.flip(lambda_axis)], rdata, cmap='magma')
plt.title('Calculated Refl. spectra')
plt.xlabel('Angle $(^o)$')
plt.ylabel('Energy (eV)')
plt.colorbar()
plt.show()

rddata_trans = rddata[:]
rddata_trans = np.flipud(rddata_trans)

plt.figure()
plt.pcolormesh(([x-dact[round(len(dact)/2)] for x in dact]), ([1240/x for x in lambda_axis]), rddata_trans, cmap='magma')  # Transpose rddata here
plt.title('Calculated Refl. spectra at 0°')
plt.xlabel('Thickness change (nm)')
plt.ylabel('Energy (eV)')
plt.colorbar()
plt.show()

tddata_trans = tddata[:]
tddata_trans = np.flipud(tddata_trans)
#tddata_trans = np.fliplr(tddata_trans)


plt.pcolormesh(([x-dact[round(len(dact)/2)] for x in dact]), ([1240/x for x in lambda_axis]), (tddata_trans), cmap='magma')  # Transpose tddata here
plt.title('Calculated Trn. spectra at 0°')
plt.xlabel('Thickness change (nm)')
plt.ylabel('Energy (eV)')
plt.colorbar()
plt.show()
