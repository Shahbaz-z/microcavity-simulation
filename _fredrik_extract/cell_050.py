tddata_trans = tddata[:]
tddata_trans = np.fliplr(tddata_trans)

ax[1].pcolormesh(([x-dact[round(len(dact)/2)] for x in dact]), ([1240/x for x in lambda_axis]), (tddata_trans), cmap='magma')  # Transpose tddata here
ax[1].set_title('Calculated Trn. spectra at varying thickness')
ax[1].set_xlabel('Thickness change (nm)')
ax[1].set_ylabel('Energy (eV)')
plt.tight_layout()
