# Flight Dynamics, Estimation, and Control

How accurately can a filter reconstruct motion from noisy measurements? How well can a controller follow a trajectory when the vehicle model is uncertain? These MATLAB and Simulink examples explore both questions with oscillators, aircraft, and spacecraft.

## Quick start

From the repository root in MATLAB, run the ground-station example to estimate a satellite's position and velocity from range and angle measurements.

```matlab
cd estimation/orbit-determination
results = OrbitDetermination(false);  % set true to display figures
cd ../..
```

The state histories use kilometers and kilometers per second. Each column represents one observation epoch. The example uses base MATLAB.

## Explore the simulations

Open each linked folder as the MATLAB current folder before running its commands. Use a fresh workspace because several scripts clear variables and close figures. Keep the folders separate on the MATLAB path to avoid overlapping helper names.

| Example | Run in MATLAB | What to examine |
| --- | --- | --- |
| [Nonlinear estimation](estimation/nonlinear-fit) | `Project3_Task1`, then `Project3_Task2` and `Project3_Task3` | Compare model sensitivities, least-squares estimates, and propagated error ellipses. |
| [Kalman filters](estimation/kalman-filters) | `Project4_All` | Compare linear, extended, and unscented filtering on oscillator measurements. |
| [Orbit determination](estimation/orbit-determination) | `results = OrbitDetermination(true)` | Inspect orbital state errors and uncertainty over time. |
| [Quadrotor](flight/quadrotor) | `Check_Project2`, then `Project2_Main_V2` | Check geometry and conservation, then select hover, spin, or straight and level flight. |
| [Relative orbital motion](flight/relative-motion) | `proj3a_main`, then `validate_optiona` | Compare two-satellite motion against an independent Kepler solution in the same workspace. |
| [Spacecraft rendezvous](flight/rendezvous) | `Validate_Project4_LQG(false)`, then `Project4_Main` | Track relative position under process and measurement noise and inspect the orbit viewer. |
| [Aircraft tracking](flight/aircraft-tracking) | `results = Project5_Main()` | Compare tracking errors and actuator limits across aerodynamic parameter variations. |

For the longer Monte Carlo experiment, run `Project3_Task4_Fast` in the nonlinear estimation folder. The default is 1,000 trials. The original serial implementation is also included.

## Requirements and validation

- Use MATLAB with Simulink for the block diagrams. The rendezvous example uses Control System Toolbox functions. The accelerated Monte Carlo script supports serial execution.
- In the quadrotor and rendezvous entry scripts, set `engine = 'matlab'` to use the numerical implementation. The default rendezvous run builds a local Simulink model and generates an HTML viewer.
- Run `Validate_Project4_LQG(true)` to compare the sampled controller with Simulink. For aircraft tracking, run `comparison = Project5_CheckSimulink(results)` immediately after the MATLAB simulation.

The quadrotor and relative-motion examples adapt existing model templates. Original function and block identifiers are retained where other files depend on them.
