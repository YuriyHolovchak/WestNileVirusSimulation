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
y_{n+1}
