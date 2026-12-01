import numpy as np
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit


#Need on friday:
# Photos and names of all equipment
# Uncertainty rating for all equipment
# Double check reflective scale 
# Maybe retake measurements
# Number of turns per coil n
# Coil radius R (m)
# External field equivalent current I0 (A)

# Experimental notes: 
# projector ruler is 12 cm end 
# 5 cm on each side
# 1 notch = 0.5cm
# 1 cm gap between middle and first notch on each side


# -- Activity 1 -- Constant current, varrying voltage

# Importing data
act1 = np.loadtxt('charge_to_mass_ratio/Constant_Current_trial_1.csv', delimiter=',', comments="#", unpack=True, skiprows=1)
voltagedata, dRight, dLeft, notch_err = act1
dRight = dRight / 2             # 0.5cm per notch
dLeft = dLeft / 2
# Space between first notch on each side is 1, so
diameter =  (dRight + dLeft + 2) * 10       # and convert to mm
radius = diameter / 2                       # Half of that is the radius
radius_err = (5 / np.sqrt(2)) * notch_err   # Left and right side uncertainties propagated together

# Linear model
def volt_model(x, a):
    return a*x
# 1 / r = a / sqrt(V)

# Setting variables for fit
x = 1 / np.sqrt(voltagedata)
y = 1 / radius

# Propagate radius uncertainty into y
y_err = radius_err / radius**2

popt1, pcov1 = curve_fit(volt_model, x, y, sigma=y_err, absolute_sigma=True)


a = popt1[0]
a_err = np.sqrt(pcov1[0, 0])

print(f"a = {a:.5f} +/- {a_err:.5f}")

# Calcualte the actual charge to mass ratio

mu0 = 4 * np.pi * 1e-7

n = ...       # Number of turns per coil
R = ...       # Coil radius (m)
I = 1.365     # Constant coil current (A)
I0 = ...      # External field equivalent current (A)

k = (1 / np.sqrt(2)) * (4/5)**(3/2) * mu0 * n / R




# Generate fitted curve
x_fit = np.linspace(min(x), max(x), 200)
y_fit = volt_model(x_fit, a)

# Plot
plt.errorbar(
        x,  
        y, 
        yerr=y_err,
        fmt='o', 
        capsize=3, 
        label='Experimental data')
plt.plot(
        x_fit, 
        y_fit, 
        label='Linear fit')
plt.xlabel(r'$1/\sqrt{\Delta V}$ ($V^{-1/2}$)')
plt.ylabel(r'$1/r$ (mm$^{-1}$)')
plt.title('Constant Current: Inverse Radius vs Inverse Voltage')
plt.legend()
plt.grid(alpha=0.3)
plt.show()

