"""
Steam Temperature Profile Along an Insulated Steam Pipe (Python version)
Author: Abiodun Grace Aiyedun

Python version of MATLAB_PROJECT_APP_2. Same model, same method.

Governing equation (steady-state energy balance on a pipe element):
    dT/dx = -K (T - T_inf),   K = h*P / (m_dot*c_p),   P = pi*D
Solved with 4th-order Runge-Kutta (RK4) and checked against the exact solution:
    T(x) = T_inf + (T_in - T_inf) * exp(-K x)

Run:
    pip install numpy matplotlib
    python steam_pipe.py            (asks for inputs)
    python steam_pipe.py --example  (uses the example values)
"""

import sys
import numpy as np
import matplotlib.pyplot as plt

EXAMPLE = {
    "L": 30.0,       # pipe length (m)
    "T_in": 200.0,   # inlet temperature (°C)
    "T_inf": 25.0,   # ambient temperature (°C)
    "D": 0.1,        # pipe diameter (m)
    "m_dot": 0.08,   # steam mass flow rate (kg/s)
    "c_p": 2000.0,   # specific heat of steam (J/kgK)
    "h": 12.0,       # heat transfer coefficient (W/m^2K)
    "N": 20,         # number of grid points
}

PROMPTS = [
    ("L", "Pipe length (m)"),
    ("T_in", "Inlet temperature (°C)"),
    ("T_inf", "Ambient temperature (°C)"),
    ("D", "Pipe diameter (m)"),
    ("m_dot", "Steam mass flow rate (kg/s)"),
    ("c_p", "Specific heat of steam (J/kgK)"),
    ("h", "Heat transfer coefficient (W/m^2K)"),
    ("N", "Number of steps"),
]


def rk4_profile(x, T_in, T_inf, K):
    """RK4 integration of dT/dx = -K (T - T_inf) on the grid x."""
    f = lambda T: -K * (T - T_inf)
    T = np.zeros(len(x))
    T[0] = T_in
    for n in range(len(x) - 1):
        dx = x[n + 1] - x[n]
        k1 = dx * f(T[n])
        k2 = dx * f(T[n] + 0.5 * k1)
        k3 = dx * f(T[n] + 0.5 * k2)
        k4 = dx * f(T[n] + k3)
        T[n + 1] = T[n] + (k1 + 2 * k2 + 2 * k3 + k4) / 6
    return T


def exact_profile(x, T_in, T_inf, K):
    """Exact analytical solution."""
    return T_inf + (T_in - T_inf) * np.exp(-K * x)


def check_inputs(v):
    """Return an error message, or None if the inputs are valid."""
    if v["L"] <= 0:
        return "Pipe length must be greater than 0 m."
    if v["D"] <= 0:
        return "Pipe diameter must be greater than 0 m."
    if v["m_dot"] <= 0:
        return "Steam mass flow rate must be greater than 0 kg/s."
    if v["c_p"] <= 0:
        return "Specific heat of steam must be greater than 0 J/kgK."
    if v["h"] < 0:
        return "Heat transfer coefficient cannot be negative."
    if v["N"] < 2 or v["N"] != int(v["N"]):
        return "Number of steps must be a whole number of at least 2."
    return None


def ask_inputs():
    """Ask the user for each input, repeating until a number is entered."""
    v = {}
    for key, label in PROMPTS:
        while True:
            try:
                v[key] = float(input(f"{label}: "))
                break
            except ValueError:
                print(f'  Please enter a number for "{label}".')
    return v


def solve(v):
    P = np.pi * v["D"]
    K = v["h"] * P / (v["m_dot"] * v["c_p"])
    N = int(v["N"])
    x = np.linspace(0, v["L"], N)

    T = rk4_profile(x, v["T_in"], v["T_inf"], K)

    # Mid-point exactly at x = L/2 (integrate RK4 from 0 to L/2)
    n_mid = max(1, round((N - 1) / 2))
    x_half = np.linspace(0, v["L"] / 2, n_mid + 1)
    T_mid = rk4_profile(x_half, v["T_in"], v["T_inf"], K)[-1]

    max_err = np.max(np.abs(T - exact_profile(x, v["T_in"], v["T_inf"], K)))
    return x, T, T_mid, max_err, K


def plot(v, x, T, T_mid, K, filename="steam_pipe_python.png"):
    x_fine = np.linspace(0, v["L"], 400)
    T_fine = exact_profile(x_fine, v["T_in"], v["T_inf"], K)

    fig, ax = plt.subplots(figsize=(8, 5))
    ax.plot(x, T, "b-", linewidth=2.5, label="RK4 profile")
    ax.plot(x_fine, T_fine, "k--", linewidth=1.2, label="Exact solution")
    ax.scatter(x[0], T[0], s=60, color="red", zorder=3, label="Inlet")
    ax.scatter(v["L"] / 2, T_mid, s=60, color="green", zorder=3, label="Mid-point (L/2)")
    ax.scatter(x[-1], T[-1], s=60, color="magenta", zorder=3, label="Outlet")
    ax.set_xlabel("Distance along pipe, x (m)")
    ax.set_ylabel("Steam temperature, T (°C)")
    ax.set_title("Steam Temperature Profile Along an Insulated Pipe\n(Python version: RK4 vs exact solution)")
    ax.grid(True, alpha=0.4)
    ax.legend()
    fig.tight_layout()
    fig.savefig(filename, dpi=150)
    print(f"\nPlot saved as {filename}")
    plt.show()


def main():
    if "--example" in sys.argv:
        v = dict(EXAMPLE)
        print("Using example values:")
        for key, label in PROMPTS:
            print(f"  {label}: {v[key]:g}")
    else:
        v = ask_inputs()

    error = check_inputs(v)
    if error:
        print(f"Invalid input: {error}")
        return

    x, T, T_mid, max_err, K = solve(v)

    print("\nResults")
    print(f"  Inlet temperature:              {T[0]:.2f} °C")
    print(f"  Mid-point (x = {v['L']/2:g} m) temperature: {T_mid:.2f} °C")
    print(f"  Outlet temperature:             {T[-1]:.2f} °C")
    print(f"  Max RK4 error vs exact:         {max_err:.2e} °C")

    plot(v, x, T, T_mid, K)


if __name__ == "__main__":
    main()
