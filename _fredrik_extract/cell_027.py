import numpy as np
import matplotlib.pyplot as plt

# Function returning array of the hopfield coefficients
def Hopfield(k, G, gamma_c, X, D, n):
    Vals = np.abs(eigh(Ham(k, G, gamma_c, X, D))[1][n])**2
    return Vals

fig, ax = plt.subplots(1,3, figsize=(12,6), sharey=True)

k_values2 = np.linspace(1.460, 1.475, 1000)

Vals = []
for k in k_values2:
    Vals.append(Hopfield(k, G, gamma_c, X, D, 0))

start = 800
stop = 950
V = [[]]*13
V2 = [[]]*13
for i in range(12):
    V[i] = [v[i] for v in Vals]
    V2[i] = [v[i] for v in Vals[start:stop]]
V[12] = [np.sum(v) for v in Vals]
V2[12] = [np.sum(v) for v in Vals[start:stop]]

colors = ['#1f77b4', '#ff7f0e', '#2ca02c', '#d62728', '#9467bd', '#8c564b',
          '#e377c2', '#7f7f7f', '#bcbd22', '#17becf', '#aec7e8', '#ffbb78']


colors  = [
    '#00FF00', '#26E60F', '#4CDC1F', '#73D32E', '#99CA3E', '#C0C14D',
    '#E6B85D', '#FFA76C', '#FF9169', '#FF7C66', '#FF6663', '#FF515F'
]

colors  = [
"#fafa6e",
"#ceef70",
"#a4e275",
"#7fd37d",
"#5cc383",
"#3db288",
"#23a089",
"#128e87",
"#137b80",
"#1d6976",
"#255767",
"#294656"
]

for i in range(12):
    ax[1].plot(k_values2, V[i], label=fr"$|a_{{{i}}}|^2$", color=colors[i])
    ax[2].plot(k_values2[start:stop], V2[i], color=colors[i])

ax[1].plot(k_values2, V[12], label="Summed", color="Black", linestyle="--")
ax[2].plot(k_values2[start:stop], V2[12], color="Black", linestyle="--")
ax[1].set_xticks([1.46, 1.465, 1.47, 1.475])

Vals = []
for k in k_values[0]:
    Vals.append(Hopfield(k, G, gamma_c, X, D, 0))

V = [[]]*12
for i in range(12):
    V[i] = [v[i] for v in Vals]

k_values2 = np.linspace(-3,3,1000)

# Define your k_values and Ham function here

Hs = []
for k in k_values2:
    Hs.append(np.abs(eigh(HamS(k, g, gamma_c, gamma_x, detuning))[1][0])**2)
    
for i in range(2):
    if i == 0:
        label = "$|Exciton|^2$"
        color = "red"
    if i == 1:
        label = "$|Cavity|^2$"
        color = "blue"
    
    ax[0].plot(k_values2, [H[i] for H in Hs], label=label, color=color)

    ax[0].plot(k_values2, [np.sum(H) for H in Hs], linestyle="--", color="black")
ax[0].set_xlabel("$k_‖$", fontsize=12)
ax[0].set_yticks([0,0.5,1])
ax[0].set_xticks([0])
ax[0].grid(True)
ax[0].set_ylabel("Probability", fontsize=12)
ax[0].set_title("A: Single exciton case")
ax[0].axvline(x=-2, color='gray', linestyle=':')
ax[0].axvline(x=2, color='gray', linestyle=':')

# Add annotations for "Zero detuning" at the crossing points
ax[0].text(-1.4, -0.1, "Zero detuning", ha='right', va='center', color='black')
ax[0].text(1.4, -0.1, "Zero detuning", ha='left', va='center', color='black')

ax[1].set_title("B: 11 excitons")
ax[1].set_xlabel("$k_‖$ (μm)", fontsize=12)
ax[2].set_xlabel("$k_‖$ (μm)", fontsize=12)
ax[1].grid(True)
ax[2].grid(True)
ax[2].set_title("C: Zoomed on last 8")




# Creating a single legend for both subplots and placing it below the subplots
fig.legend(fontsize=12, loc='lower center',  bbox_to_anchor=(0.5, 0), shadow=False, ncol=8)

plt.tight_layout(rect=[0, 0.1, 1, 0.9])
plt.show()
