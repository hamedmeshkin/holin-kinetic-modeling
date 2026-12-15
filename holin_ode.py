
import numpy as np
from scipy.integrate import solve_ivp
from scipy.integrate import cumulative_trapezoid
import matplotlib.pyplot as plt
from scipy.optimize import brentq
from scipy.integrate import trapezoid

def holin_ode(t, y, params):
    M, A = y
    s, k_off, k_ass, k_diss = params
    dMdt = s - k_off*M - k_ass*M + k_diss*A
    dAdt = k_ass*M - k_diss*A

    return [dMdt, dAdt]

    
    
# Initial conditions
y0 = [0.0, 0.0]  # [M0, A0]

# Example parameters (illustrative, not fitted)
s = 0.1060
k_off = 0.1047
k_ass = 0.1047
k_diss = 0.1047
k_lys = 0.7140 # Lysis parameter (illustrative, not fitted)

 

params = [s, k_off, k_ass, k_diss]

# Simulation time (minutes)
t_span = (0, 500)
t_eval = np.linspace(0, 500, 501)

# Solve the ODEs
sol = solve_ivp(
    holin_ode,
    t_span,
    y0,
    args=(params,),
    t_eval=t_eval,
    method="RK45"
)

# Extract the results
t = sol.t
M = sol.y[0]
A = sol.y[1]


def mean_lysis(k_lys):
	# Calculate lysis hazard
	hazard = k_lys * A
	# Calculate cumulative hazard
	H_cum = cumulative_trapezoid(hazard, t, initial=0)
	# Calculate survival probability
	S = np.exp(-H_cum)
	# Calculate lysis-time probability density
	f = hazard * S
	T_mean = np.trapezoid(S, t) # Mean lysis time (if nearly all cells have lysed)
	# Second moment
	second_moment = 2 * np.trapezoid(t * S, t)
	# Variance
	variance = second_moment - T_mean**2
	# Standard deviation
	std_lysis = np.sqrt(max(variance, 0))
	# Squared coefficient of variation
	CV2 = variance / T_mean**2
	return T_mean ,S,f,CV2,variance
    
T_exp = 59.4
def error(k_lys):
    return mean_lysis(k_lys)[0] - T_exp


k_lys_fit = brentq(error, 1e-7, 0.1)

plt.plot(t, M, label="Membrane holin (M)")
plt.plot(t, A, label="Assembled holin (A)")

plt.xlabel("Time (min)")
plt.ylabel("Holin amount")
plt.legend()
plt.show()

T_mean ,S ,f, CV2 ,variance= mean_lysis(k_lys_fit)

# Probability of lysis within simulation window
prob_lysis = 1 - S[-1]
print("Probability of lysis:", prob_lysis)
print("Mean lysis time:", mean_lysis)


plt.figure(figsize=(8, 4))

#plt.plot(t, S, label="Survival probability")
plt.plot(t, f, label="Lysis-time density")

plt.xlabel("Time (min)")
plt.ylabel("Probability / density")
plt.legend()
plt.grid(alpha=0.3)
plt.show()
