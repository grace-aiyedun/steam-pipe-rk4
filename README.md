# Steam Pipe Temperature Profile App (MATLAB)

A MATLAB App Designer app that predicts how steam cools as it flows along an insulated pipe.

**Author:** Abiodun Grace Aiyedun

## What it does

You enter the pipe and flow conditions, and the app computes and plots the steam temperature along the pipe. It shows the inlet, mid-point and outlet temperatures.

**Inputs:** pipe length, inlet temperature, ambient temperature, pipe diameter, steam mass flow rate, specific heat of steam, heat transfer coefficient and number of steps.

## The engineering

A steady-state energy balance on a small pipe element gives:

```
dT/dx = -K (T - T_inf),   where K = h·P / (m_dot·c_p) and P = π·D
```

The app solves this with the **4th-order Runge-Kutta (RK4)** method. It then checks the result against the exact solution:

```
T(x) = T_inf + (T_in - T_inf) · e^(-K·x)
```

It plots both curves together and reports the maximum RK4 error.

## Features

- RK4 numerical solver
- Exact analytical solution plotted alongside, to verify the result
- Maximum error reported
- Inlet, mid-point (exactly at L/2) and outlet temperatures marked on the plot
- Input validation with clear error messages, so the app doesn't crash
- Compute and Reset buttons

## How to run

1. Open MATLAB (R2021a or later recommended).
2. Put `MATLAB_PROJECT_APP_2.m` in your current folder.
3. Type `MATLAB_PROJECT_APP_2` in the Command Window and press Enter.
4. Fill in the inputs and press **Compute**.

## Python version

`steam_pipe.py` is a Python version of the same model, using the same RK4 method, mid-point and input checks.

```
pip install numpy matplotlib
python steam_pipe.py --example   # run the example below
python steam_pipe.py             # enter your own values
```

Example (L = 30 m, T_in = 200 °C, T_inf = 25 °C, D = 0.1 m, m_dot = 0.08 kg/s, c_p = 2000 J/kgK, h = 12 W/m²K, N = 20):

| | Temperature |
|---|---|
| Inlet | 200.00 °C |
| Mid-point (x = 15 m) | 147.90 °C |
| Outlet | 111.31 °C |
| Max RK4 error vs exact | 1.00 × 10⁻⁶ °C |

![Python output: RK4 vs exact solution](steam_pipe_python.png)

## Tools

MATLAB · App Designer · Python · NumPy · Matplotlib · numerical methods (RK4) · heat transfer
