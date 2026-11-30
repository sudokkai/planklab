import numpy as np
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit
# Libraries

# Known values
p_sq_thickness = 7.82                   # Measured in (mm) with caliper
t = p_sq_thickness * 1000               # Putting thickness into (um) to match wavelength(s)
p_sq_thickness_err = 0.01               # Uncertainty from the caliper (mm) ** check
t_err = p_sq_thickness_err * 1000     # um
intial_temp_of_alum = 24.1              # degrees celcius


# -- Activity 1 -- (green laser)


# Importing data for the green laser
greenlaser = np.loadtxt('interferometer/greenlaser_second_trial.csv', delimiter=',', comments="#", unpack=True, skiprows=1)
g_dist, greenlaser_N, greenlaser_err = greenlaser




# Separating the two trials (The mirror distance was reset at the 13th place in the csv since fringes became too hard to see)
trial1_dist = g_dist[1:12]
trial2_dist = g_dist[13:21]

# Displacement (dx) between consecutive readings in absolute value
dx1 = np.abs(np.diff(trial1_dist))
dx2 = np.abs(np.diff(trial2_dist))
delta_x = np.concatenate((dx1, dx2))

# Corresponding fringes counted of each dx
N1 = greenlaser_N[2:12]
N2 = greenlaser_N[14:21]
N = np.concatenate((N1, N2))

# and their respective error(s)
err1 = greenlaser_err[2:12]
err2 = greenlaser_err[14:21]
N_err = np.concatenate((err1, err2))

# delta_x, N, and N_err are just the lists of values from our data, converted into change in x, change in fringes, and uncertainty respectively

# For plotting purposes only : Making the points be of the cumulative displacement and fringe count so that points don't overlap.
x1_cumulative = np.cumsum(dx1)
x2_cumulative = np.cumsum(dx2)
N1_cumulative = np.cumsum(N1)
N2_cumulative = np.cumsum(N2)

err1_cumulative = np.sqrt(np.cumsum(err1**2))
err2_cumulative = np.sqrt(np.cumsum(err2**2))


# -- Uncertainty in the distance readings: -- 

sigma_position = 0.5   # um, uncertainty in each position reading
# Defined by micrometer markings being physically large enough to distinguish the middle, but the smallest tick size being 1um

# Displacement = x2 - x1, so:
# Uncertainty in one displacement, assuming independent position readings (simplified quadrature equation)
sigma_dx = np.sqrt(2) * sigma_position



# Wavelength model (N lambda = 2 deltaX) 
# Fitted using a linear model of the form y=mx
def wvl_model(x, m):
    return m*x         



# Curve fit for the wavelength using fringe-count uncertainties only
popt1, pcov1 = curve_fit(wvl_model, delta_x, N, sigma=N_err, absolute_sigma=True)
# Getting the optimized values
m_opt = popt1[0]
# Uncertainties = diagonals of pcov1
m_err = np.sqrt( pcov1[0, 0] )

# Iterative effective-variance fit
for i in range(100):            # Running the slope update 100 times

    # Convert horizontal uncertainty into equivalent fringe-count uncertainty
    N_eff_err = np.sqrt(N_err**2 + (m_opt * sigma_dx)**2)

    # Fit using the newly combined uncertainty
    popt_new, pcov_new = curve_fit(wvl_model, delta_x, N, sigma=N_eff_err, absolute_sigma=True)
    m_new = popt_new[0]

    # Check whether the slope has begun to barely change
    if np.isclose(m_new, m_opt, rtol=1e-10):       # Checking if its change is within 1e-10     
        m_opt = m_new
        pcov1 = pcov_new
        break                                      # If so, stop updating the value

    m_opt = m_new                                  # Otherwise, update the value and run again!
    pcov1 = pcov_new
# ** Note that this method is an aproximation. Because the consecutive displacements share position readings, the uncertainties of adjacent displacement readings are actually correlated.
# ** However, this method is a good approximation.



# Final slope and its uncertainty
m_err = np.sqrt(pcov1[0, 0])

# Final effective uncertainties
N_eff_err = np.sqrt(N_err**2 + (m_opt * sigma_dx)**2)


# Calculate wavelength
Lambda_opt = 2/m_opt
# Propagation through Lambda = 2/m
Lambda_err = 2 * m_err / m_opt**2


# Residuals
predicted_value1 = wvl_model(delta_x, m_opt)
residuals = N - predicted_value1

# Chi-squared using the effective uncertainty
chi_squared = np.sum((residuals / N_eff_err)**2)
degrees_freedom = len(N) - len(popt1)
reduced_chi_squared = chi_squared / degrees_freedom


# Printing results
print("Slope: ", m_opt, "+/- ",  m_err, "fringes/um")
print("Wavelength: ", Lambda_opt, "+/- ", Lambda_err, "um")
print("Wavelength: ", Lambda_opt*1000, "+/- ",  Lambda_err*1000, "nm")
print("Residuals:", residuals)
print("Fringe uncertainties: ", N_eff_err)
print("Normalized residuals: ", residuals / N_eff_err)

print("Trial 1:")
print("Displacement:", dx1)
print("Fringes:", N1)

print("\nTrial 2:")
print("Displacement:", dx2)
print("Fringes:", N2)

print("\nFringes per micrometre:")
print(N / delta_x)


# Testing results by fitting each trial independently
popt_trial1, pcov_trial1 = curve_fit(wvl_model, dx1, N1, sigma=err1, absolute_sigma=True)
popt_trial2, pcov_trial2 = curve_fit(wvl_model, dx2, N2, sigma=err2, absolute_sigma=True)
# Calculate wavelengths
lambda_trial1 = 2 / popt_trial1[0]
lambda_trial2 = 2 / popt_trial2[0]
print("Trial 1 wavelength:", lambda_trial1 * 1000, "nm")
print("Trial 2 wavelength:", lambda_trial2 * 1000, "nm")

residuals1 = N1 - wvl_model(dx1, *popt_trial1)
residuals2 = N2 - wvl_model(dx2, *popt_trial2)

chi1 = np.sum((residuals1 / err1)**2)
chi2 = np.sum((residuals2 / err2)**2)

red_chi1 = chi1 / (len(N1) - len(popt_trial1))
red_chi2 = chi2 / (len(N2) - len(popt_trial2))

print("Trial 1 reduced chi-squared:", red_chi1)
print("Trial 2 reduced chi-squared:", red_chi2)


# Ploting activity 1 (green laser wavelength)

# Creating fitted time so that the curve can be plotted all the way through the data points
fitted_x = np.linspace(0, max(max(x1_cumulative), max(x2_cumulative)), 200)
plt.figure(figsize=(8, 6))
# Plotting trials 1 and 2's data points seperately 
plt.errorbar(
        x1_cumulative,          # Note that this plot uses the CUMULATIVE change in x. This is not directly what the fit is based off of, but it is here so that the data's alingment with the fit can be assessed
        N1_cumulative,
        yerr=err1_cumulative,
        color='blue',
        fmt='o',
        label='Trial 1' )
# Trial 2 CUMULATIVE x
plt.errorbar(
        x2_cumulative,
        N2_cumulative,
        yerr=err2_cumulative,
        color='purple',
        fmt='o',
        label='Trial 2' )
# Plotting the function
plt.plot(
        fitted_x,
        wvl_model(fitted_x, m_opt), # This uses the fit from the non cumulative calculation
        color='green',
        label='Linear fit' )
plt.xlabel(r'Cumulative Mirror Displacement $\Delta x_{\mathrm{total}}$ ($\mu$m)')
plt.ylabel('Cumulative Number of Fringes Disappeared, $N_{\mathrm{total}}$')
plt.title('Green Laser: Total Fringe Count vs. Total Mirror Displacement')
plt.legend()
plt.grid(alpha=0.3)

# Plot of the residuals
plt.figure(figsize=(8, 6))
plt.errorbar(
        delta_x,
        residuals,
        yerr=N_eff_err,
        fmt='o',
        color='blue',
        capsize=3,
        label='Residuals ± uncertainty' )
plt.axhline(0, color='black', linestyle='--', linewidth=1)   # zero-reference line
plt.title("Green Laser: Residuals of Linear Fit")
plt.figtext(0.01, 0.01, "Reduced Chi Squared: "+str(reduced_chi_squared), fontsize=12, style="italic", color="gray",)  
plt.xlabel(r'Mirror Displacement Interval $\Delta x$ ($\mu$m)')
plt.ylabel('Residuals (fringes)')
plt.legend()
plt.grid(alpha=0.3)

# Final note:
# The wavelength and its statistical uncertainty were obtained from a weighted linear fit using an effective variance that accounts approximately 
# for uncertainties in both the fringe counts and mirror displacements. Correlations between consecutive displacement intervals were neglected. Will be included in report.

# -- Activity 2 -- (plastic square index of refraction)

# Importing data
act2 = np.loadtxt('interferometer/plastic_square_2.csv', delimiter=',', comments="#", unpack=True, skiprows=1)
angle_deg, angle_min, N_dis, N_dis_err = act2

# Cutting out first data point and making the N points cumulative
N_dis = np.cumsum(N_dis[1:11])
# Same for cumulartive uncertainty except its the squared product
N_dis_err = np.sqrt(np.cumsum(N_dis_err[1:11]**2))
print(N_dis)
print(len(N_dis))

angle_min = angle_min / 60                 # Converting minutes into decimals of degrees
full_angles = angle_deg + angle_min        # Adding the minutes to the degrees
full_angles = full_angles * np.pi / 180    # Converting to radians
reference_angle = full_angles[0]

# Calculate angles relative to the reference angle
theta = full_angles[1:11] - reference_angle

# Quadratic model: N = a * ((theta**2 - 2 * theta * theta_0)
# where theta is the rotation from the 320 degree starting position, and
# theta_0 is the signed angular offset the starting position to perpendicular incidence
def ref_model(theta, a, theta_0):
    return a * (theta**2 - 2*theta*theta_0)

# N = t/lambda theta^2 (1 - 1/n)
# a = t / lambda (1 - 1/n)

# Optimized curve coefficient and uncertainty
popt2, pcov2 = curve_fit(ref_model, theta, N_dis, sigma=N_dis_err, absolute_sigma=True)
a_opt, theta_0 = popt2
a_err, theta_0_err = np.sqrt(np.diag(pcov2))

# Calculate index of refraction
n_opt = 1 / (1 - (a_opt * Lambda_opt / t))


# Propagate uncertainty in a, wavelength, and thickness
dn_da = (Lambda_opt / t) / (1 - a_opt * Lambda_opt / t)**2
dn_dlambda = (a_opt / t) / (1 - a_opt * Lambda_opt / t)**2
dn_dt = -(a_opt * Lambda_opt / t**2) / (1 - a_opt * Lambda_opt / t)**2

# And error in n
n_err = np.sqrt((dn_da * a_err)**2 + (dn_dlambda * Lambda_err)**2 + (dn_dt * t_err)**2)

# Calculating residuals = real values - predicted values
predicted_value2 = ref_model(theta, * popt2)
residuals2 = N_dis - predicted_value2

# Calculating reduced chi squared
chi_squared2 = np.sum((residuals2 / N_dis_err)**2)
degrees_freedom2 = len(N_dis) - len(popt2)
reduced_chi_squared2 = chi_squared2 / degrees_freedom2

# Ploting activity 2 (index of refraction)

# Creating fitted time so that the curve can be plotted all the way through the data points
fitted_x2 = np.linspace(0, max(theta), 200)
plt.figure(figsize=(8, 6))
plt.errorbar(
        theta,          
        N_dis,
        yerr=N_dis_err,
        color='blue',
        fmt='o',
        label='Trial 1' )
plt.plot(
        fitted_x2,
        ref_model(fitted_x2, a_opt, theta_0),
        color='green',
        label='Quadratic fit' )
plt.title('Plastic Square: Cumulative Fringe Count vs. Angular Displacement')
plt.xlabel(r'Angular Displacement from Initial Position, $\theta$ (rad)')
plt.ylabel(r'Cumulative Number of Fringes Disappeared, $N_{\mathrm{total}}$')
plt.legend()
plt.grid(alpha=0.3)

# Plot of the residuals
plt.figure(figsize=(8, 6))
plt.errorbar(
        theta,
        residuals2,
        yerr=N_dis_err,
        fmt='o',
        color='blue',
        capsize=3,
        label='Residuals ± uncertainty' )
plt.axhline(0, color='black', linestyle='--', linewidth=1)   # zero-reference line
plt.title('Plastic Square: Residuals of Quadratic Fit')
plt.figtext(0.01, 0.01, "Reduced Chi Squared: "+str(reduced_chi_squared2), fontsize=12, style="italic", color="gray",)  
plt.xlabel(r'Angular Displacement from Initial Position, $\theta$ (rad)')
plt.ylabel('Residuals in Fringe Count (fringes)')
plt.legend()
plt.grid(alpha=0.3)

# ** Note about uncertainty: 
# The uncertainty in the refractive index was determined through standard uncertainty propagation, accounting for uncertainties in the fitted coefficient, 
# laser wavelength, and plastic thickness. The cumulative fringe-count uncertainties were calculated by adding the individual measurement variances in quadrature. 
# Correlations between successive cumulative measurements were neglected in the weighted curve fit, which represents a simplifying approximation.

# -- Activity 3 -- (thermal expansion coefficient)

# Known values
rod_length = 8.9         # cm
rod_length_err = 0.05    # cm

l0 = 8.9 * 10000         # Convert cm to um 
l0_err = 0.05 * 10000    

# Importing data 
act3 = np.loadtxt('interferometer/temperature.csv', delimiter=',', comments="#", unpack=True, skiprows=1)
temp, N_temp, N_temp_err = act3

# Initial temperature and relative temperatures
T0 = temp[0]
delta_T = temp - T0

# Linear model
def temp_model(x, c):
    return x * c

# Curve fit: exclude initial point because its uncertainty is zero
popt3, pcov3 = curve_fit(temp_model, delta_T[1:], N_temp[1:], sigma=N_temp_err[1:], absolute_sigma=True)
c_opt = popt3[0]
c_err = np.sqrt(pcov3[0,0])

# Calculate thermal expansion coefficient
alpha = (c_opt * Lambda_opt) / (2*l0)

# Partial derivatives for propagated uncertainty
dalpha_dc = Lambda_opt / (2 * l0)
dalpha_dlambda = c_opt / (2 * l0)
dalpha_dl0 = -(c_opt * Lambda_opt) / (2 * l0**2)

# Propagating independent uncertanties
alpha_err = np.sqrt((dalpha_dc * c_err)**2 + (dalpha_dlambda * Lambda_err)**2 + (dalpha_dl0 * l0_err)**2)

# Calculate residuals
predicted_N = temp_model(delta_T[1:], c_opt)
residuals3 = N_temp[1:] - predicted_N

# Reduced chi-squared
chi_squared3 = np.sum((residuals3 / N_temp_err[1:])**2)
dof3 = len(residuals3) - len(popt3)
reduced_chi_squared3 = chi_squared3 / dof3

# Ploting activity 3 (thermal expansion)
fitted_T = np.linspace(0, max(delta_T), 100)
plt.figure(figsize=(8, 6))
plt.errorbar(
        delta_T,
        N_temp,
        yerr=N_temp_err,
        fmt='o',
        capsize=3,
        label='Experimental data' )
plt.plot(
        fitted_T,
        temp_model(fitted_T, c_opt),
        color='green',
        label='Linear fit' )
plt.xlabel(r'Temperature Change, $\Delta T$ ($^\circ$C)')
plt.ylabel('Cumulative Number of Fringes, N')
plt.title('Aluminium: Fringe Count vs. Temperature Change')
plt.legend()
plt.grid(alpha=0.3)
# Plot of the residuals
plt.figure(figsize=(8, 6))
plt.errorbar(
        delta_T[1:],
        residuals3,
        yerr=N_temp_err[1:],
        fmt='o',
        color='blue',
        capsize=3,
        label='Residuals ± uncertainty' )
plt.axhline(0, color='black', linestyle='--', linewidth=1)   # zero-reference line
plt.title('Aluminium: Residuals of Linear Fit')
plt.figtext(0.01, 0.01, "Reduced Chi Squared: "+str(reduced_chi_squared3), fontsize=12, style="italic", color="gray",)  
plt.xlabel(r'Temperature Change, $\Delta T$ ($^\circ$C)')
plt.ylabel('Residuals in Fringe Count (fringes)')
plt.legend()
plt.grid(alpha=0.3)


# -- Activity 4 -- (red LED wavelength and spectral bandwidth)

# Importing data
redled = np.loadtxt('interferometer/redled.csv',delimiter=',',comments="#",unpack=True,skiprows=1)
red_dist, red_N, red_err = redled

# Displacement between consecutive readings
delta_x_red = np.abs(np.diff(red_dist))

# Corresponding fringe counts
N_red = red_N[1:]

# Separating the three trials
trial1_red = red_dist[0:4]
trial2_red = red_dist[4:8]
trial3_red = red_dist[8:12]

# Displacement between consecutive readings
dx1_red = np.abs(np.diff(trial1_red))
dx2_red = np.abs(np.diff(trial2_red))
dx3_red = np.abs(np.diff(trial3_red))

# Appending list of all of the values
delta_x_red = np.concatenate((dx1_red, dx2_red, dx3_red))

# Corresponding fringe counts
N1_red = red_N[1:4]
N2_red = red_N[5:8]
N3_red = red_N[9:12]
N_red = np.concatenate((N1_red, N2_red, N3_red))

# And same for the uncertainty (even though all the uncertainty values are the same...)
N1_red_err = red_err[1:4]
N2_red_err = red_err[5:8]
N3_red_err = red_err[9:12]

N_red_err = np.concatenate((N1_red_err, N2_red_err, N3_red_err))

# Same linear model as activity 1
def red_model(x, m):
    return m * x

# Uncertainty in each displacement
# Assumes the same position-reading uncertainty as Activity 1
sigma_dx_red = np.sqrt(2) * sigma_position

# Initial curve fit and optimized values
popt4a, pcov4a = curve_fit(red_model, delta_x_red, N_red, sigma=N_red_err, absolute_sigma=True)
m_red = popt4a[0]
m_red_err = np.sqrt(pcov4a[0, 0])

# Iterative effective-variance fit
for i in range(100):

    # Combine vertical and horizontal uncertainties
    N_red_eff_err = np.sqrt(N_red_err**2 + (m_red * sigma_dx_red)**2)

    # Refit using combined uncertainties
    popt_new, pcov_new = curve_fit(red_model, delta_x_red, N_red, sigma=N_red_eff_err, absolute_sigma=True)
    m_new = popt_new[0]

    # Check convergence
    if np.isclose(m_new, m_red, rtol=1e-10):
        m_red = m_new
        pcov4a = pcov_new
        break

    m_red = m_new
    pcov4a = pcov_new

# Final slope and uncertainty
m_red_err = np.sqrt(pcov4a[0, 0])

# Final effective uncertainties
N_red_eff_err = np.sqrt(N_red_err**2 + (m_red * sigma_dx_red)**2)


# Known green laser wavelength (nm)
Lambda_green_known = 532

# Calculate wavelength. Same relationship as before
Lambda_red = 2 / m_red                                       # um
# Calculating a calibrated wavelength by using the 'ideal' wavelength of the green laser
Lambda_red_calibrated = Lambda_green_known * m_opt / m_red   # nm
# Note: I am unsure of if this is what they want us to do to 'calibrate' the wavelength. Instructions seem unclear...

# Uncertainty
Lambda_red_err = 2 * m_red_err / m_red**2                    # um
 
# Residuals
predicted_red = red_model(delta_x_red, m_red)
residuals_red = N_red - predicted_red

# Reduced chi-squared
chi_red = np.sum((residuals_red / N_red_eff_err)**2)
dof_red = len(N_red) - len(popt4a)
reduced_chi_red = chi_red / dof_red

# Activity part 2: Spectral bandwidth

# Importing data
redled2 = np.loadtxt('interferometer/redled_ZPD.csv',delimiter=',',comments="#",unpack=True,skiprows=1)
# Calculating the displacement from the ZPD until the fringes disappear (um)
startpos = redled2[0]
endpos = redled2[1]


dx_zpd = np.abs( endpos - startpos )

# Uncertainty in the two position readings
sigma_zpd_position = 0.5  # um, assumed same as Activity
sigma_dx_zpd = np.sqrt(2) * sigma_zpd_position

# Coherence length and ints uncertainty 
L_c = 2 * dx_zpd
L_c_err = 2 * sigma_dx_zpd

# Spectral bandwidth (using directly measured red LED wavelength)
delta_lambda = Lambda_red**2 / L_c               

# Partial derivatives
ddelta_dlambd = 2 * Lambda_red / L_c
ddelta_dLc = -(Lambda_red**2) / L_c**2

# Propagate uncertainty
delta_lambda_err = np.sqrt((ddelta_dlambd * Lambda_red_err)**2 + (ddelta_dLc * L_c_err)**2)

# Convert bandwidth and uncertainty from um to nm
delta_lambda_nm = delta_lambda * 1000
delta_lambda_nm_err = delta_lambda_err * 1000

# Plotting activity 4 
# Fitted x
fitted_x3 = np.linspace(0, max(delta_x_red) + 0.5, 100)
plt.figure(figsize=(8, 5))
plt.errorbar(
        delta_x_red, 
        N_red,
        yerr=N_red_err,
        fmt='o',
        capsize=4,
        label='Experimental data' )
# Fitted line
plt.plot(
        fitted_x3,
        red_model(fitted_x3, m_red),
        label=f'Linear fit: N = ({m_red:.3f})Δx' )
plt.axhline(0, color='black', linestyle='--', linewidth=1)   # zero-reference line
plt.title('Red LED: Fringe Count vs. Mirror Displacement')
plt.xlabel('Mirror Displacement, Δx (µm)')
plt.ylabel('Number of Fringes, N')
plt.legend()
plt.grid(alpha=0.3)

# Plotting residuals
plt.figure(figsize=(8, 5))
plt.errorbar(
        delta_x_red, 
        residuals_red,
        yerr=N_red_err,
        fmt='o',
        capsize=4 )
plt.axhline(y=0, color='black', linestyle='--')
plt.title('Red LED: Residuals of Linear Fit')
plt.figtext(0.01, 0.01, "Reduced Chi Squared: "+str(reduced_chi_red), fontsize=12, style="italic", color="gray",)  
plt.xlabel('Mirror Displacement, Δx (µm)')
plt.ylabel('Residuals (Fringes)')
plt.legend()
plt.grid(alpha=0.3)

# Plotting the estimated red LED spectral bandwidth

# Central wavelength in nm, so first convert
lambda_center = Lambda_red * 1000

# Treat calculated bandwidth as the Gaussian FWHM
fwhm = delta_lambda_nm
sigma_spectrum = fwhm / (2 * np.sqrt(2 * np.log(2)))

# Wavelength range around the central wavelength
wavelengths = np.linspace(lambda_center - 3*fwhm, lambda_center + 3*fwhm, 500)

# Illustrative Gaussian spectral intensity
intensity = np.exp(-0.5 * ((wavelengths - lambda_center) / sigma_spectrum)**2)

# Actual plot
plt.figure(figsize=(8, 5))
plt.plot(
        wavelengths,
        intensity,
        label='Illustrative Gaussian spectrum')
plt.axvspan(    # Shade the FWHM bandwidth
        lambda_center - fwhm/2,
        lambda_center + fwhm/2,
        alpha=0.2,
        label=f'Bandwidth = {fwhm:.2f} nm')
plt.axvline(
        lambda_center,
        linestyle='--',
        label=f'Central wavelength = {lambda_center:.2f} nm')
plt.xlabel('Wavelength (nm)')
plt.ylabel('Relative spectral intensity')
plt.title('Red LED: Estimated Spectral Bandwidth')
plt.legend()
plt.grid(alpha=0.3)
plt.tight_layout()


# End results printing

print("\n-- ACTIVITY 1: GREEN LASER WAVELENGTH --")

print(f"Fitted slope: {m_opt:.5f} ± {m_err:.5f} fringes/um")
print(f"Wavelength: {Lambda_opt*1000:.2f} ± {Lambda_err*1000:.2f} nm")
print(f"Reduced chi-squared: {reduced_chi_squared:.3f}")


print("\n-- ACTIVITY 2: REFRACTIVE INDEX --")   

print(f"Fitted coefficient (a): {a_opt:.2f} ± {a_err:.2f} rad^-2")
print(f"Fitted angular offset (theta_0): {np.degrees(theta_0):.3f} ± {np.degrees(theta_0_err):.3f} degrees")
print(f"Refractive index (n): {n_opt:.5f} ± {n_err:.5f}")
print(f"Reduced chi-squared: {reduced_chi_squared2:.3f}")


print("\n-- ACTIVITY 3: THERMAL EXPANSION --")

print(f"Slope: {c_opt:.5f} ± {c_err:.5f} fringes/°C")
print(f"Thermal expansion coefficient: {alpha:.5e} ± {alpha_err:.5e} K^-1")
print(f"Reduced chi-squared: {reduced_chi_squared3:.3f}")


print("\n-- ACTIVITY 4A: RED LED WAVELENGTH --")

print(f"Slope: {m_red:.5f} ± {m_red_err:.5f} fringes/um")
print(f"Direct wavelength: {Lambda_red*1000:.2f} ± {Lambda_red_err*1000:.2f} nm")
print(f"Reduced chi-squared: {reduced_chi_red:.3f}")


print("\n-- ACTIVITY 4B: SPECTRAL BANDWIDTH --")

print(f"Coherence length: {L_c:.2f} ± {L_c_err:.2f} um")
print(f"Spectral bandwidth: {delta_lambda_nm:.5f} ± {delta_lambda_nm_err:.5f} nm")

plt.show()