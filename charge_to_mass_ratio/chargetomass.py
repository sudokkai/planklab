import numpy as np
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit


#Need on friday:
# Photos and names of all equipment
#                       should use 2x keysight 34461A digital multimeter i think
# Uncertainty rating for all equipment
# Double check reflective scale 
# Maybe retake measurements
# Number of turns per coil n
# Coil radius R (m)
# External field equivalent current I0 (A)

# Materials list:
# 8 Banana cables

# Keysight manual
# Above 2 years for mutlimeter time
# Range is lowest decimal of measrueamenbt (V: 0.001) (A: 0.000001)

# Experimental notes: 
# projector ruler is 12 cm end 
# 5 cm on each side
# 1 notch = 0.5cm
# 1 cm gap between middle and first notch on each side

# Physical constants
mu0 = 4 * np.pi * 1e-7
n = 130           # Number of turns per coil
n_err = 0
D = 32            # Diameter of the coils (cm)
D_err = 0.05 * 2  # Ruler with 0.1cm notches, 2 sides of error
R = (D/2) / 100   # Coil radius (m)
R_err = (D_err/2) / 100
I1 = 1.365        # Constant coil current (A)
I1_err = 0.000001 # find from the keysight manual
I0 = ...          # External field equivalent current (A)
I0_err = 0        # Found through curve fitting later

# -- Activity 1 -- Constant voltage, varrying current
act1_1 = np.loadtxt('charge_to_mass_ratio/Constant_Voltage_trial_1.csv', delimiter=',', comments="#", unpack=True, skiprows=1)
act1_2 = np.loadtxt('charge_to_mass_ratio/Constant_Voltage_trial_2.csv', delimiter=',', comments="#", unpack=True, skiprows=1)
# Ignore trial 1 for now; using trial 2 since it had more data points
currentdata, dRight1, dLeft1, notch_err1 = act1_2

dRight1 = dRight1 / 2                         # 0.5cm per notch
dLeft1 = dLeft1 / 2
# Space between first notch on each side is 1, so
diameter1 =  (dRight1 + dLeft1 + 2) * 10      # and convert to mm
radius1 = diameter1 / 2                       # Half of that is the radius
radius_err1 = (5 / np.sqrt(2)) * notch_err1   # Left and right side uncertainties propagated together

#  C / r = a
# Linear model
def current_model(I, a, b):
    return a*I + b
# Where 1 / r = A / sqrt()

# Transform variables
x = currentdata
y = 1 / radius1

# Propagate radius uncertainty into y
y_err1 = radius_err1 / radius1**2

# Curve fitting
popt1, pcov1 = curve_fit(current_model, x, y, sigma=y_err1, absolute_sigma=True)
a1, b1 = popt1
a1_err, b1_err = np.sqrt(np.diag(pcov1))

# Calculate residuals
predicted_1 = current_model(x, a1, b1)
residuals1 = y - predicted_1

# Calculate reduced chi-squared
chi_squared1 = np.sum((residuals1 / y_err1)**2)
dof1 = len(residuals1) - len(popt1)
reduced_chi_squared1 = chi_squared1 / dof1

# Generate fitted curve
x_fit1 = np.linspace(min(x), max(x), 200)
y_fit1 = current_model(x_fit1, a1, b1)

# Plot
plt.figure(figsize=(8, 6))
plt.errorbar(
        x, 
        y,
        yerr=y_err1,
        fmt='o',
        capsize=3,
        label='Experimental data')
plt.plot(
        x_fit1, 
        y_fit1, 
        label='Linear fit')
plt.xlabel('Coil current (A)')
plt.ylabel(r'Inverse radius $1/r$ (mm$^{-1}$)')
plt.title('Constant Voltage: Inverse Radius vs Coil Current')
plt.legend()
plt.grid(alpha=0.3)
# Plot of the residuals
# Plot residuals
plt.figure(figsize=(8, 4))
plt.errorbar(
        x,
        residuals1,
        yerr=y_err1,
        fmt='o',
        capsize=3,
        label='Residuals')
plt.axhline(0, color='red', linestyle='--', label='Zero residual')
plt.xlabel('Coil current (A)')
plt.ylabel(r'Residuals in $1/r$ (mm$^{-1}$)')
plt.title('Activity 1: Residuals')
plt.figtext(0.01, 0.01, "Reduced Chi Squared: "+str(reduced_chi_squared1), fontsize=12, style="italic", color="gray",)  
plt.legend()
plt.grid(alpha=0.3)


# -- Activity 2 -- Constant current, varrying voltage

# Importing data
act2 = np.loadtxt('charge_to_mass_ratio/Constant_Current_trial_1.csv', delimiter=',', comments="#", unpack=True, skiprows=1)
voltagedata, dRight2, dLeft2, notch_err2 = act2
dRight2 = dRight2 / 2             # 0.5cm per notch
dLeft2 = dLeft2 / 2
# Space between first notch on each side is 1, so
diameter2 =  (dRight2 + dLeft2 + 2) * 10       # and convert to mm
radius2 = diameter2 / 2                       # Half of that is the radius
radius_err2 = (5 / np.sqrt(2)) * notch_err2   # Left and right side uncertainties propagated together

# Linear model
def volt_model(x, a):
    return a*x
# 1 / r = a / sqrt(V)

# Setting variables for fit
x = 1 / np.sqrt(voltagedata)
y = 1 / radius2

# Propagate radius uncertainty into y
y_err2 = radius_err2 / radius2**2

popt2, pcov2 = curve_fit(volt_model, x, y, sigma=y_err2, absolute_sigma=True)
a2 = popt2[0]
a2_err = np.sqrt(pcov2[0, 0])

# Calculate residuals
predicted_2 = volt_model(x, a2)
residuals2 = y - predicted_2

# Reduced chi-squared
chi_squared2 = np.sum((residuals2 / y_err2)**2)
dof2 = len(residuals2) - len(popt2)
reduced_chi_squared2 = chi_squared2 / dof2


# Generate fitted curve
x_fit = np.linspace(min(x), max(x), 200)
y_fit = volt_model(x_fit, a2)

# Plot
plt.figure(figsize=(8, 6))
plt.errorbar(
        x,  
        y, 
        yerr=y_err2,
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
# Plot of the residuals
plt.figure(figsize=(8, 4))
plt.errorbar(
        x,
        residuals2,
        yerr=y_err2,
        fmt='o',
        capsize=3,
        label='Residuals')
plt.axhline(0, color='red', linestyle='--')
plt.xlabel(r'$1/\sqrt{\Delta V}$ ($V^{-1/2}$)')
plt.ylabel(r'Residuals in $1/r$ (mm$^{-1}$)')
plt.title('Activity 2: Residuals')
plt.figtext(0.01, 0.01, "Reduced Chi Squared: "+str(reduced_chi_squared2), fontsize=12, style="italic", color="gray",)  
plt.legend()
plt.grid(alpha=0.3)

# Helmholtz coil constant
k = (1 / np.sqrt(2)) * (4/5)**(3/2) * mu0 * n / R
# Uncertainty in k
k_err = k * np.sqrt((n_err / n)**2 + (R_err / R)**2)

# Calculate I0 from constant-voltage fit
I0 = np.sqrt(2) * b1 / a1

# Propagate uncertainty using covariance matrix
dI0_da = -np.sqrt(2) * b1 / a1**2
dI0_db = np.sqrt(2) / a1

# The uncertainty in the slope and intercept are correlated, so we use their covariance to find the uncertainty in I0:
I0_var = (dI0_da**2 * pcov1[0, 0] + dI0_db**2 * pcov1[1, 1] + 2 * dI0_da * dI0_db * pcov1[0, 1])

I0_err = np.sqrt(max(I0_var, 0))

# Calculate external magnetic field
Be = k * I0
# Uncertainty in Be
Be_err = np.sqrt((I0 * k_err)**2 + (k * I0_err)**2)

# Constant curent fit
A1 = a2 * 1000               # Convert mm^-1 to m^-1
A1_err = a2_err * 1000       # ^

# Final e/m value
em = A1**2 / (k**2 * (I1 + I0/np.sqrt(2))**2)

# Full relative uncertainty
relative_em_err = 2 * np.sqrt((A1_err / A1)**2 + (R_err / R)**2 + (n_err / n)**2+ (I1_err**2 + I0_err**2 / 2) / (np.sqrt(2)*I1 + I0)**2)

# Absolute uncertainty
em_err = em * relative_em_err

# Print results
print(f"I0 = {I0:.5f} A")
print(f"External magnetic field = {Be:.5e} T")
print(f"e/m = {em:.5e} +/- {em_err:.2e} C/kg")
print(f"Reduced Chi Squared of activity 1: {reduced_chi_squared1:.4}")
print(f"Reduced Chi Squared of activity 2: {reduced_chi_squared2:.4}")

plt.show()