
import numpy as np
from scipy.integrate import solve_ivp
from scipy.integrate import cumulative_trapezoid
import matplotlib.pyplot as plt
from scipy.optimize import brentq
from scipy.integrate import trapezoid
import cma
from cma.optimization_tools import EvalParallel2
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
 
def holin_ode(t, y, params):
    M, A, H, I1, I2  = y
    s, k_off, k_diss ,k_ass, k_lys,n = params
    dMdt = s - k_off*M - k_ass*M + k_diss*A
    dAdt = k_ass*M - k_diss*A
    
    A_pos = max(A, 0.0)
    hazard = k_lys * A_pos**n / (1 + A_pos**n)
    S = np.exp(-H)
    
    dHdt = hazard
    dI1dt = S
    dI2dt = 2*t*S

    return [dMdt, dAdt, dHdt, dI1dt, dI2dt]


def mean_lysis(params):
	# Solve the ODEs
	sol = solve_ivp(holin_ode, t_span, y0, args=(params,), t_eval=t_eval, method="LSODA",  rtol=1e-9, atol=1e-11)
	s,k_off ,k_diss ,k_ass, k_lys,n = params
	# Extract the results
	S = np.exp(-sol.y[2])
	f = sol.y[2] * S
	
	T_mean = sol.y[3, -1] # Mean lysis time (if nearly all cells have lysed)
	# Second moment
	second_moment = sol.y[4, -1]
	# Variance
	variance = second_moment - T_mean**2
	# Standard deviation
	std_lysis = np.sqrt(max(variance, 0))
	# Squared coefficient of variation
	CV2 = variance / T_mean**2
	return T_mean, CV2, std_lysis,S,f
    
 
def loss_function(params):	
#  params_Normal = decode_pars(params)	
#  params_Normal = params
  # Unpack the 1D vector into named model parameters
  T_mean, CV2, std_lysis,_ ,_= mean_lysis(params)
  error_mean =  (T_mean - 59.4) / 59.4
  error_spread = (std_lysis - 5.6) / 5.6

  return error_mean**2 + error_spread**2


    
    
# Initial conditions
y0 = [0.0, 0.0, 0.0, 0.0,0.0]  # [M0, A0]

# Simulation time (minutes)
t_span = (0, 150)
t_eval = np.linspace(0, 150, 1001)

# than small parameters (decay_rate)
param_scales =  [1] * 5 


#k_diss       | Estimated: 151.8192
#k_ass        | Estimated:   0.0500
#k_lys        | Estimated:   1.7185
# Set [lower_bounds, upper_bounds] for each parameter
lower_bounds = np.array([1e-2, 1e-2, 1e-2, 1e-2, 1e-2, 1e-2])
upper_bounds = np.array([100, 100, 100, 100, 100, 20])


pmax = 10
def encode_pars(pars): 
	return pmax*np.log10(pars/lower_bounds)/np.log10(upper_bounds/lower_bounds)

def decode_pars(ind):
	return lower_bounds*(upper_bounds/lower_bounds) ** (ind/pmax)

x0 = np.array([0.5, 1.5, 1.5,1.5, 0.5,0.5])
#x0 = encode_pars(x0)
# Initial global step size
sigma0 = 1
options = {
    "bounds": [lower_bounds, upper_bounds],
    "CMA_stds": param_scales,
    "popsize": 512,  # Optional: increase population size for tougher landscapes
    "maxiter": 512,  # Maximum generations
    "verb_disp": 50,  # Print status every 50 iterations
}

# --- 4. Run the Optimizer ---
with EvalParallel2(loss_function, number_of_processes=32) as parallel_obj:
	best_params, es = cma.fmin2(None, x0, sigma0, options=options,parallel_objective=parallel_obj,)

#best_params = decode_pars(best_params)
param_names = ["s","k_off", "k_diss", "k_ass", "k_lys","n"]
print("\n--- Optimization Complete ---")
print(f"Final MSE Loss: {es.result.fbest:.4f}\n")
for name, est in zip(param_names, best_params):
  print(f"{name:12s} | Estimated: {est:8.4f}")

  
print()  
T_mean, CV2, std_lysis, S ,f = mean_lysis(best_params)
print(f"T_mean: {T_mean:8.4f}")
print(f"std_lysis: {std_lysis:8.4f}")
print(f"CV2: {CV2:8.4f}")
print(f"Final survival probability: {S[-1]:8.4f}")
print(f"Probability of lysis: {1-S[-1]:8.4f}")  
  
# #########################################################
 
fig, ax1 = plt.subplots(figsize=(9, 5), layout="constrained")

# Left axis: Survival probability
ax1.plot(t_eval, S, color="blue", lw=2, label="Survival probability, S(t)")

ax1.set_xlabel("Time (min)", fontsize=12)
ax1.set_ylabel("Survival probability, S(t)", color="blue", fontsize=12)
ax1.tick_params(axis="y", labelcolor="blue")
ax1.set_ylim(0, 1.05)
ax1.grid(alpha=0.3)

# Right axis: Lysis-time probability density
ax2 = ax1.twinx()

ax2.plot(t_eval, f, color="red", lw=2, label="Lysis-time density, f(t)")

ax2.set_ylabel("Probability density, f(t) (min$^{-1}$)", color="red", fontsize=12)
ax2.tick_params(axis="y", labelcolor="red")
ax2.set_ylim(bottom=0)

# Combined legend
lines1, labels1 = ax1.get_legend_handles_labels()
lines2, labels2 = ax2.get_legend_handles_labels()

ax1.legend(lines1 + lines2, labels1 + labels2, loc="upper right", frameon=False)

ax1.set_title("Holin Lysis: Survival and Lysis-Time Distribution", fontsize=13)

# Save to PDF
with PdfPages("S_f.pdf") as pdf:
    pdf.savefig(fig, bbox_inches="tight")

plt.close(fig)

