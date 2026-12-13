# West Nile Virus Transmission Simulation

A C++ implementation of a compartmental mathematical model for simulating West Nile virus (WNV) transmission among humans, birds, and mosquitoes. The program numerically integrates a system of nine coupled ordinary differential equations (ODEs) with the fourth-order Runge–Kutta method (RK4). The source also contains an optional 3 × 3 spatial extension that redistributes infected mosquitoes between towns using a distance-dependent Gaussian weight.

> **Project scope:** The single-town simulation is enabled by default. The spatial-grid simulation is present in the source code but is commented out in `main()`. This repository currently contains the simulation source, not a set of published plots or validated numerical findings.

## Model overview

The model represents each population using epidemiological compartments.

| Population | Variable | Meaning |
|---|---:|---|
| Humans | $S_h$ | Susceptible humans |
| Humans | $E_h$ | Exposed humans |
| Humans | $I_h$ | Infected humans |
| Humans | $H_h$ | Hospitalized humans |
| Humans | $R_h$ | Recovered humans |
| Birds | $S_b$ | Susceptible birds |
| Birds | $I_b$ | Infected birds |
| Mosquitoes | $S_m$ | Susceptible mosquitoes |
| Mosquitoes | $I_m$ | Infected mosquitoes |

The implemented transmission cycle includes transmission from infected mosquitoes to birds, from infected birds to mosquitoes, and from infected mosquitoes to humans. Human compartments describe progression through exposure, infection, hospitalization, and recovery. Human infections do not appear as a source of mosquito infection in the implemented equations.

### Differential equations

The following equations reproduce the compartment flows implemented in `Town::derivatives()`.

Define the total human and bird populations as

$$
N_h = S_h + E_h + I_h + H_h + R_h,
\qquad
N_b = S_b + I_b.
$$

The infection terms used by the implementation are

$$
\lambda_h = \frac{b_2\beta_3(1-cq)I_m}{N_h},
\qquad
\lambda_b = \frac{b_1\beta_2 I_m}{N_b},
\qquad
\lambda_m = \frac{b_1\beta_1 I_b}{N_b}.
$$

The nine equations are

$$
\begin{aligned}
\frac{dS_h}{dt} &= \pi_h - \lambda_h S_h - \mu_h S_h,\\
\frac{dE_h}{dt} &= \lambda_h S_h - \mu_h E_h - \alpha E_h,\\
\frac{dI_h}{dt} &= \alpha E_h - \mu_h I_h - \delta I_h,\\
\frac{dH_h}{dt} &= \delta I_h - \mu_h H_h - d_h H_h - \tau H_h,\\
\frac{dR_h}{dt} &= \tau H_h - \mu_h R_h,\\[4pt]
\frac{dS_b}{dt} &= \pi_b - \lambda_b S_b - \mu_b S_b,\\
\frac{dI_b}{dt} &= \lambda_b S_b - \mu_b I_b - d_b I_b,\\[4pt]
\frac{dS_m}{dt} &= \pi_m - \lambda_m S_m - \mu_m S_m,\\
\frac{dI_m}{dt} &= \lambda_m S_m - \mu_m I_m.
\end{aligned}
$$

Here, $\pi$ denotes a recruitment rate, $\mu$ a natural mortality rate, $b_1$ and $b_2$ mosquito biting rates, and $\beta_1$, $\beta_2$, and $\beta_3$ transmission probabilities. The remaining parameters are:

- $d_b$ and $d_h$: disease-induced mortality rates for birds and humans.
- $\alpha$: rate at which exposed humans progress to the infected compartment.
- $\delta$: rate at which infected humans are hospitalized.
- $\tau$: rate at which hospitalized humans recover.
- $q$: personal-protection efficacy; $c$: fraction of the community complying with protection protocols.

### Default initial conditions and parameters

The default single-town initial state is

$$
(S_h,E_h,I_h,H_h,R_h,S_b,I_b,S_m,I_m)
= (10000,0,100,0,0,900,100,100000,1000).
$$

The parameter values configured in `main()` are:

| Parameter | Default value | Description |
|---|---:|---|
| $\pi_h$ | 30 | Human recruitment rate |
| $\pi_b$ | 1,000 | Bird recruitment rate |
| $\pi_m$ | 22,000 | Mosquito recruitment rate |
| $\mu_h$ | $1/(70 \times 365)$ | Human natural mortality rate |
| $\mu_b$ | $1/1000$ | Bird natural mortality rate |
| $\mu_m$ | $1/14$ | Mosquito natural mortality rate |
| $q$, $c$ | 0, 0 | Personal-protection efficacy and community compliance |
| $b_1$, $b_2$ | 0.09, 0.09 | Mosquito biting-rate parameters (as initialized in `main()`) |
| $\beta_1$ | 0.16 | Bird-to-mosquito transmission probability |
| $\beta_2$ | 0.88 | Mosquito-to-bird transmission probability |
| $\beta_3$ | 0.88 | Mosquito-to-human transmission probability |
| $d_b$ | $5 \times 10^{-5}$ | Bird disease-induced mortality rate |
| $d_h$ | $5 \times 10^{-7}$ | Human disease-induced mortality rate |
| $\alpha$, $\delta$, $\tau$ | $1/14$ each | Human progression, hospitalization, and recovery rates |

The simulation uses a time step of $\Delta t = 0.005$ days and a default end time of 400 days. These values are hard-coded in `main()` and can be changed there.

**Parameter implementation note:** `main()` initializes $b_2$ as $0.09(1-cq)$, while the human infection term in `Town::derivatives()` also multiplies by $(1-cq)$. With the default settings $q=c=0$, this has no effect. Before experimenting with nonzero protection settings, review whether this factor is intended to be applied once or twice.

## Numerical method: fourth-order Runge–Kutta

The ODE system is advanced in time using the classical fourth-order Runge–Kutta method. For an ODE system written as $y' = f(t,y)$ and a time step $h$, the method calculates

$$
\begin{aligned}
k_1 &= f(t_n,y_n),\\
k_2 &= f\left(t_n+\frac{h}{2},y_n+\frac{h}{2}k_1\right),\\
k_3 &= f\left(t_n+\frac{h}{2},y_n+\frac{h}{2}k_2\right),\\
k_4 &= f(t_n+h,y_n+hk_3),\\[4pt]
y_{n+1} &= y_n + \frac{h}{6}(k_1+2k_2+2k_3+k_4).
\end{aligned}
$$

The four derivative evaluations are implemented in `Town::rk4Step()`. The model derivatives are calculated in `Town::derivatives()`.

## Optional spatial extension

The source includes a `spreadInfection()` function for a grid of towns. For two grid locations $(i,j)$ and $(k,l)$, it calculates their Euclidean grid distance

$$
d = \sqrt{(i-k)^2+(j-l)^2}
$$

and a Gaussian distance weight

$$
w(d) = \exp\left(-\frac{d^2}{\sigma^2}\right),
$$

where $\sigma$ controls how strongly distance affects redistribution. The function transfers a weighted amount of the source town's infected-mosquito compartment to another town.

The example grid is 3 × 3. Initially, the towns are assigned a common uninfected state and the town at index `(2, 2)` is given the single-town initial state. The spatial simulation and its output code are commented out in `main()`, so they do not run in the default configuration.

This is a simple exploratory redistribution mechanism: the Gaussian weights are not normalized into a calibrated movement-probability distribution. Its behavior should therefore be interpreted as a prototype spatial extension rather than a validated mosquito-movement model.

## Output

Running the default configuration writes `WestNileData.txt` in the working directory. The file contains one row per time step, with the time and the nine compartment values:

| Output quantity | Model variable |
|---|---:|
| Susceptible humans | $S_h$ |
| Exposed humans | $E_h$ |
| Infected humans | $I_h$ |
| Hospitalized humans | $H_h$ |
| Recovered humans | $R_h$ |
| Susceptible birds | $S_b$ |
| Infected birds | $I_b$ |
| Susceptible mosquitoes | $S_m$ |
| Infected mosquitoes | $I_m$ |

**Source-code note:** The current output header calls the $E_h$ column `AsyHumans`, but the corresponding differential equation represents exposed humans. The header should be renamed to `ExposedHumans` to avoid ambiguity.

If the spatial block in `main()` is enabled, it is set up to write town-level infected-mosquito percentages to `TownGridData.txt` and `TownGridDataMATLAB.txt`. These files are not produced by the default single-town run.

No plots or numerical result figures are included in this repository at present. The exported text data can be used as input for a separate plotting or analysis workflow.

## Implementation details

- **Language:** C++ (C++11 or later).
- **Design:** The `Town` class stores a town's nine-compartment state and model parameters.
- **ODE evaluation:** `Town::derivatives()` calculates the derivatives of all compartments.
- **Integration:** `Town::rk4Step()` performs one RK4 step, while `Town::step()` advances the simulation clock and state.
- **Data export:** `Town::run()` writes the single-town time series to a text file.
- **Spatial redistribution:** `spreadInfection()` implements the optional grid-based infected-mosquito transfer.

The implementation uses the C++ standard library; no third-party dependencies are required.

## Build and run

### Requirements

- A C++ compiler with C++11 support or later (for example, `g++`).
- The C++ standard library.

### Compile

Place the source file in the project directory and compile it. For a source file named `main.cpp`:

```bash
g++ -std=c++11 -O2 -Wall -Wextra -pedantic main.cpp -o wnv_simulation
```

If your source file has a different name, replace `main.cpp` with that filename.

### Run

On Linux or macOS:

```bash
./wnv_simulation
```

On Windows PowerShell:

```powershell
.\wnv_simulation.exe
```

The default run creates `WestNileData.txt` in the directory from which the executable is launched.

## Project structure

A simple starting structure for this source-only project is:

```text
west-nile-virus-simulation/
├── README.md
└── main.cpp
```

The source filename can be changed to match the actual file you add to the repository.

## References

1. C. Bowman, A. B. Gumel, P. van den Driessche, J. Wu, and H. Zhu, “A mathematical model for assessing control strategies against West Nile virus,” *Bulletin of Mathematical Biology*, vol. 67, pp. 1107–1133, 2005. https://doi.org/10.1016/j.bulm.2005.01.002
2. E. Cheever, “Fourth Order Runge-Kutta,” *Linear Physical Systems Analysis*, Swarthmore College. https://lpsa.swarthmore.edu/NumInt/NumIntFourth.html

## Skills demonstrated

C++ programming · Object-oriented design · Epidemiological compartmental modeling · Systems of ordinary differential equations · Numerical integration · Fourth-order Runge–Kutta · Spatial modeling · Scientific data export
