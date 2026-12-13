# West Nile Virus Transmission Simulation

A C++ implementation of a compartmental mathematical model simulating West Nile virus (WNV) transmission among humans, birds, and mosquitoes. The program numerically solves a system of nine coupled ordinary differential equations (ODEs) using the fourth-order Runge–Kutta method (RK4).

The project also includes an optional spatial extension that models the redistribution of infected mosquitoes between neighboring and distant towns using a Gaussian distance-dependent function.

## 1. Mathematical Model

The model divides the three populations into epidemiological compartments, representing their different infection states.

### Human population

| Variable | Description |
|---|---|
| $S_h$ | Susceptible humans |
| $E_h$ | Exposed humans |
| $I_h$ | Infected humans |
| $H_h$ | Hospitalized humans |
| $R_h$ | Recovered humans |

### Bird population

| Variable | Description |
|---|---|
| $S_b$ | Susceptible birds |
| $I_b$ | Infected birds |

### Mosquito population

| Variable | Description |
|---|---|
| $S_m$ | Susceptible mosquitoes |
| $I_m$ | Infected mosquitoes |

The transmission cycle involves infected mosquitoes transmitting the virus to birds and humans, and infected birds transmitting the virus back to mosquitoes.

Human infections progress through the exposed, infected, hospitalized, and recovered compartments.

### System of differential equations

The total human and bird populations are defined as:

$$
N_h = S_h + E_h + I_h + H_h + R_h
$$

$$
N_b = S_b + I_b
$$

For convenience, define the following infection terms:

$$
\lambda_h = \frac{b_2\beta_3(1-cq)I_m}{N_h}
$$

$$
\lambda_b = \frac{b_1\beta_2 I_m}{N_b}
$$

$$
\lambda_m = \frac{b_1\beta_1 I_b}{N_b}
$$

The resulting system of nine differential equations is:

**Humans:**

$$
\frac{dS_h}{dt} = \pi_h - \lambda_h S_h - \mu_h S_h
$$

$$
\frac{dE_h}{dt} = \lambda_h S_h - \mu_h E_h - \alpha E_h
$$

$$
\frac{dI_h}{dt} = \alpha E_h - \mu_h I_h - \delta I_h
$$

$$
\frac{dH_h}{dt} = \delta I_h - \mu_h H_h - d_h H_h - \tau H_h
$$

$$
\frac{dR_h}{dt} = \tau H_h - \mu_h R_h
$$

**Birds:**

$$
\frac{dS_b}{dt} = \pi_b - \lambda_b S_b - \mu_b S_b
$$

$$
\frac{dI_b}{dt} = \lambda_b S_b - \mu_b I_b - d_b I_b
$$

**Mosquitoes:**

$$
\frac{dS_m}{dt} = \pi_m - \lambda_m S_m - \mu_m S_m
$$

$$
\frac{dI_m}{dt} = \lambda_m S_m - \mu_m I_m
$$

### Model parameters

The model incorporates demographic, epidemiological, and intervention-related parameters.

| Parameter | Description |
|---|---|
| $\pi_h,\pi_b,\pi_m$ | Recruitment rates for humans, birds, and mosquitoes |
| $\mu_h,\mu_b,\mu_m$ | Natural mortality rates |
| $b_1$ | Mosquito biting rate for birds |
| $b_2$ | Mosquito biting rate for humans |
| $\beta_1$ | Bird-to-mosquito transmission probability |
| $\beta_2$ | Mosquito-to-bird transmission probability |
| $\beta_3$ | Mosquito-to-human transmission probability |
| $d_b$ | Disease-induced mortality rate for birds |
| $d_h$ | Disease-induced mortality rate for humans |
| $\alpha$ | Human incubation progression rate |
| $\delta$ | Human hospitalization rate |
| $\tau$ | Human recovery rate |
| $q$ | Efficacy of personal protection |
| $c$ | Fraction of the community complying with protection protocols |

## 2. Numerical Method: Fourth-Order Runge–Kutta

The system of coupled ordinary differential equations is solved numerically using the classical fourth-order Runge–Kutta (RK4) method.

For a general initial-value problem,

$$
\frac{dy}{dt} = f(t,y)
$$

the method calculates four intermediate slopes:

$$
k_1 = f(t_n,y_n)
$$

$$
k_2 = f\left(t_n+\frac{h}{2},y_n+\frac{hk_1}{2}\right)
$$

$$
k_3 = f\left(t_n+\frac{h}{2},y_n+\frac{hk_2}{2}\right)
$$

$$
k_4 = f(t_n+h,y_n+hk_3)
$$

The solution is then updated according to:

$$
y_{n+1} = y_n+\frac{h}{6}(k_1+2k_2+2k_3+k_4)
$$

where $h$ represents the integration time step.

The method is implemented in the `rk4Step()` function, while the system derivatives are calculated in `derivatives()`.

The default simulation uses:

- **Time step:** 0.005 days.
- **Simulation duration:** 400 days.
- **Number of time steps:** 80,000.

## 3. Initial Conditions and Simulation Parameters

The default single-town simulation starts with the following population distribution:

| Compartment | Initial population |
|---|---:|
| Susceptible humans | 10,000 |
| Exposed humans | 0 |
| Infected humans | 100 |
| Hospitalized humans | 0 |
| Recovered humans | 0 |
| Susceptible birds | 900 |
| Infected birds | 100 |
| Susceptible mosquitoes | 100,000 |
| Infected mosquitoes | 1,000 |

The default parameter values configured in `main()` are:

| Parameter | Value |
|---|---:|
| $\pi_h$ | 30 |
| $\pi_b$ | 1,000 |
| $\pi_m$ | 22,000 |
| $\mu_h$ | $1/(70 \times 365)$ |
| $\mu_b$ | $1/1000$ |
| $\mu_m$ (intended value) | $1/14$ |
| $q$ | 0 |
| $c$ | 0 |
| $b_1$ | 0.09 |
| $b_2$ | 0.09 (with default protection settings) |
| $\beta_1$ | 0.16 |
| $\beta_2$ | 0.88 |
| $\beta_3$ | 0.88 |
| $d_b$ | $5 \times 10^{-5}$ |
| $d_h$ | $5 \times 10^{-7}$ |
| $\alpha$ | $1/14$ |
| $\delta$ | $1/14$ |
| $\tau$ | $1/14$ |

The rates are configured with a time scale measured in days.

## 4. Spatial Extension: Multiple Towns

In addition to the single-town simulation, the source code includes an implementation for simulating virus transmission across a two-dimensional grid of towns.

The example configuration uses a 3 × 3 grid. Initially, all towns receive a population distribution without infected individuals. The town at position `(2, 2)` is then assigned the infected initial state used in the single-town simulation.

### Gaussian distance-dependent redistribution

The spatial model uses the Euclidean distance between two grid locations:

$$
d = \sqrt{(i-k)^2+(j-l)^2}
$$

The redistribution factor is calculated using a Gaussian function:

$$
w(d) = \exp\left(-\frac{d^2}{\sigma^2}\right)
$$

where:

- $d$ is the distance between two towns.
- $\sigma$ controls the influence of distance on redistribution.
- $w(d)$ determines the fraction of infected mosquitoes transferred between two locations.

The `spreadInfection()` function uses this factor to redistribute infected mosquitoes between towns.

The implementation updates town populations sequentially, transferring infected mosquitoes from one town to another during the grid iteration.

The spatial simulation is optional and is commented out in the default configuration of `main()`.

## 5. Output and Data Export

The program exports simulation data into text files that can be used for further analysis and visualization.

### Single-town simulation

The default configuration generates:

`WestNileData.txt`

The file contains the evolution of all nine population compartments over time, including:

- Human population compartments.
- Susceptible and infected bird populations.
- Susceptible and infected mosquito populations.

Each row contains the simulation time followed by the corresponding population values.

### Spatial simulation

When the spatial simulation block is enabled, two additional files are configured for output:

- `TownGridData.txt` – Stores the infected mosquito percentages for each town at each simulation step.
- `TownGridDataMATLAB.txt` – Exports the time and infected mosquito percentages in a format suitable for further processing in MATLAB.

The infected mosquito percentage is calculated as:

$$
P_m = \frac{I_m}{S_m+I_m}
$$

These files are generated only when the spatial simulation block is enabled.

No plots or precomputed simulation results are included in this repository. The exported data can be used to produce visualizations using external tools.

## 6. Implementation Details

The project is implemented in C++ using an object-oriented approach.

The main components are:

**`Town` class**

Represents an individual town and stores its nine population compartments, epidemiological parameters, and simulation time.

**`derivatives()`**

Calculates the derivatives of all nine population compartments according to the mathematical model.

**`rk4Step()`**

Performs one fourth-order Runge–Kutta integration step.

**`step()`**

Updates the town's population state and advances simulation time.

**`run()`**

Executes the single-town simulation and exports the results to `WestNileData.txt`.

**`spreadInfection()`**

Implements distance-dependent redistribution of infected mosquitoes between towns in the spatial extension.

The implementation relies entirely on the C++ standard library and does not require external dependencies.

## 7. Requirements

- C++ compiler supporting C++11 or later.
- Standard C++ library.

## 8. Compilation and Execution

Clone the repository:

```bash
git clone https://github.com/YuriyHolovchak/WestNileVirusSimulation
cd WestNileVirusSimulation
```

Compile the source code:

```bash
g++ -std=c++11 -O2 -Wall -Wextra -pedantic WestNileVirus.cpp -o wnv_simulation
```

Run the executable:

**Linux / macOS:**

```bash
./wnv_simulation
```

**Windows (PowerShell):**

```powershell
.\wnv_simulation.exe
```

The default simulation generates `WestNileData.txt` in the current working directory.

## 9. Current Implementation Notes

The following details should be considered when interpreting or extending the implementation:

- The single-town simulation is enabled by default; the spatial simulation is optional.
- The current spatial redistribution updates populations in place, making the result dependent on iteration order. The Gaussian weights are not normalized into a probability distribution.
- The default spatial parameter is $\sigma=10000$. Given the small 3 × 3 grid, this makes the Gaussian weights very close to one across the grid, so distance has little influence on the transfer factor.
- The protection factor $(1-cq)$ appears both in the initialization of $b_2$ and in the human infection equations. With nonzero protection settings, it is therefore applied twice.
- The `mu_m` parameter is configured as $1/14$ in `main()`, but it is omitted from the `Town` constructor initialization lists. Consequently, the mosquito natural mortality term uses an uninitialized value in the current source. This must be corrected before interpreting simulation output as scientifically meaningful.
- The exposed human compartment is named `AsyHumans` in the current output header, although its mathematical role in the equations is the exposed compartment $E_h$.

## 10. References

1. C. Bowman, A. B. Gumel, P. van den Driessche, J. Wu, and H. Zhu, "A mathematical model for assessing control strategies against West Nile virus," *Bulletin of Mathematical Biology*, vol. 67, pp. 1107–1133, 2005.

   https://doi.org/10.1016/j.bulm.2005.01.002

2. E. Cheever, "Fourth Order Runge-Kutta," *Linear Physical Systems Analysis*, Swarthmore College.

   https://lpsa.swarthmore.edu/NumInt/NumIntFourth.html

---

**Technologies and concepts:** C++ | Object-Oriented Programming | Mathematical Modeling | Ordinary Differential Equations | Numerical Integration | Fourth-Order Runge–Kutta | Epidemiological Modeling | Spatial Simulation | Scientific Computing
