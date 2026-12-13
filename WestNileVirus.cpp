#include <iostream>
#include <cmath>
#include <array>
#include <random>
#include <fstream>
#include <vector>
using namespace std;

class Town {

    std::array<double, 9> state; // Sh, Eh, Ih, Hh, Rh, Sb, Ib, Sm, Im, Nh, Nb, Nm
    // The rates will be in days.
    double pi_h, pi_b, pi_m; // Recruitment rates
    double mu_h, mu_b, mu_m; // Lifespan rates 1/lifespan.
    double q, c; // q = Efficacy of personal protection. c = Fraction of community complying with protocols.
    double b1, b2; // b1 = rate of biting of birds by mosquitoes. b2 = rate of biting of humans by mosquitoes.
    double beta1, beta2, beta3; // Probability of transmissions from bird to mosquito, mosq to bird, mosq to human.
    double db, dh; // WNV-induced death rate for birds, humans.
    double alpha; // Incubation period of humans rate (1/incubation period in days)
    double delta; // Hospitalization rate for humans.
    double tau; // Recovery rate for humans (1/recovery time in days)
    double dt; // Time step
    double t; // Current time
    std::mt19937 gen; // Random number generator
    std::uniform_real_distribution<> dis;

    std::array<double, 9> derivatives(const std::array<double, 9>& s) const { // Gives all derivatives.
        double Sh = s[0], Eh = s[1], Ih = s[2], Hh = s[3], Rh = s[4], Sb = s[5], Ib = s[6], Sm = s[7], Im = s[8];
        return {
            pi_h-b2*beta3*(1-c*q)*Im*Sh/(Sh+Eh+Ih+Hh+Rh)-mu_h*Sh,                              // dSh/dt
            b2*beta3*(1-c*q)*Im*Sh/(Sh+Eh+Ih+Hh+Rh)-mu_h*Eh-alpha*Eh,                          // dEh/dt
            alpha*Eh-mu_h*Ih-delta*Ih,                                                 // dIh/dt
            delta*Ih-mu_h*Hh-dh*Hh-tau*Hh,                                             // dHh/dt
            tau*Hh-mu_h*Rh,                                                            // dRh/dt
            pi_b-b1*beta2*Im*Sb/(Sb+Ib)-mu_b*Sb,                                       // dSb/dt
            b1*beta2*Im*Sb/(Sb+Ib)-mu_b*Ib-db*Ib,                                      // dIb/dt
            pi_m-b1*beta1*Sm*Ib/(Sb+Ib)-mu_m*Sm,                                       // dSm/dt
            b1*beta1*Sm*Ib/(Sb+Ib)-mu_m*Im,                                            // dIm/dt
        };
    }

    /* For RK4, use this citation: Erik Cheever. “Fourth Order Runge-Kutta.” Linear Physical Systems Analysis,
     * Swarthmore College. https://lpsa.swarthmore.edu/NumInt/NumIntFourth.html */

    std::array<double, 9> rk4Step(const std::array<double, 9>& y, double h) { // 4th Order Runge Kutta
        auto k1 = derivatives(y);

        std::array<double, 9> y2;
        for (int i = 0; i < 9; ++i) y2[i] = y[i] + h/2 * k1[i];
        auto k2 = derivatives(y2);

        for (int i = 0; i < 9; ++i) y2[i] = y[i] + h/2 * k2[i];
        auto k3 = derivatives(y2);

        for (int i = 0; i < 9; ++i) y2[i] = y[i] + h * k3[i];
        auto k4 = derivatives(y2);

        std::array<double, 9> result;
        for (int i = 0; i < 9; ++i) {
            result[i] = y[i] + h/6 * (k1[i] + 2*k2[i] + 2*k3[i] + k4[i]);
        }
        return result;
    }

public:

    Town() : state{0, 0, 0, 0, 0, 0, 0, 0, 0}, pi_h(0), pi_b(0), pi_m(0), mu_h(0), mu_b(0), q(0), c(0), b1(0), b2(0),
    beta1(0), beta2(0), beta3(0), db(0), dh(0), alpha(0), delta(0), tau(0), dt(0), t(0),
    gen(std::random_device{}()), dis(0.0, 1.0) {
        // Default constructor with zero or placeholder initialization.
    }

    Town(const std::array<double, 9>& initial_state, // Town constructor, used for initialization.
    double pi_h, double pi_b, double pi_m,
    double mu_h, double mu_b, double mu_m,
    double q, double c,
    double b1, double b2,
    double beta1, double beta2, double beta3,
    double db, double dh,
    double alpha, double delta, double tau, double dt)
        : state(initial_state),
          pi_h(pi_h), pi_b(pi_b), pi_m(pi_m),
          mu_h(mu_h), mu_b(mu_b), mu_m(mu_m),
          q(q), c(c),
          b1(b1), b2(b2),
          beta1(beta1), beta2(beta2), beta3(beta3),
          db(db), dh(dh),
          alpha(alpha), delta(delta), tau(tau),
          dt(dt), t(0), gen(std::random_device{}()), dis(0.0, 1.0) {}

    void step() { // Performs the steps that rk4 takes.
        state = rk4Step(state, dt);
        t += dt;
    }

    double getInfectedMosquitoPercentage() const { // Gets the infected mosquito percentage
        return state[8] / (state[7] + state[8]);
    }

    void run(double tmax) {
        std::ofstream outfile;
        outfile.open("WestNileData.txt");

        outfile << "Time"
                      << " SusHumans" << " AsyHumans" << " InfHumans" << " HosHumans" << " RecHumans"
                      << " SusBirds" << " InfBirds"
                      << " SusMosquitos" << " InfMosquitos" << std::endl;
        while (t < tmax) {
            outfile << t << " "
                      << state[0] << " " << state[1] << " " << state[2] << " " << state[3] << " " << state[4]
                      << " " << state[5] << " " << state[6]
                      << " " << state[7] << " " << state[8] << std::endl;
            step();
        }
    }

    void setState(std::array<double, 9> initial_state) { // Sets the state of the middle town.
        for (int i = 0; i < 9; ++i) state[i] = initial_state[i];
    }

    double getState(int i) {
        return state[i];
    }

    void giveInfection(double infectionNumber) {
        state[8] -= infectionNumber;
        if (state[8] < 0) state[8] = 0;
    }

    void receiveInfection(double infectionNumber) { // Gets infection percentage and infects a town.
        state[8] += infectionNumber;
    }
};

void spreadInfection (Town** Towns, int rows, int cols, double sigma) {
    for (int i = 0; i < rows; ++i) {
        for (int j = 0; j < cols; ++j) {
            for (int k = 0; k < rows; ++k) {
                for (int l = 0; l < cols; ++l) {
                    if (i == k && j == l) continue;
                    double distance = sqrt(pow(i - k, 2) + pow(j - l, 2));
                    double spreadFactor = exp(-distance * distance / (sigma * sigma));
                    double infectionToSpread = Towns[k][l].getState(8) * spreadFactor;
                    Towns[k][l].giveInfection(infectionToSpread);
                    Towns[i][j].receiveInfection(infectionToSpread);
                    /* The way that this loop works makes the mosquitoes go to one area first, and then causes there
                     * to be less mosquitoes that go to other areas. This would a good way to model mosquitoes liking
                     * one area more than another. */
                }
            }
        }
    }
}

double yearToDayRateConvert(double yearRate) {
    double dayRate = 1 - pow(1-yearRate,1/365);
    return dayRate;
}

int main() {

    std::array<double, 9> initial_state = {10000, 0, 100, 0, 0, 900, 100, 100000, 1000};
    std::array<double, 9> all_state = {10000, 0, 100, 0, 0, 1000, 0, 100000, 0};

    /* For all the different coefficient values, use this citation: C. Bowman, A.B. Gumel, P. van den Driessche, J. Wu,
     * H. Zhu. “A mathematical model for assessing control strategies against West Nile virus.” Bulletin of Mathematical
     * Biology, vol. 67, pp. 1107-1133, 2005. doi: 10.1016/j.bulm.2005.01.002. */

    double pi_h = 30., pi_b = 1000., pi_m = 2.2*pow(10,4);
    double mu_h = 1./(70*365), mu_b = 1./1000, mu_m = 1./14;
    double q = 0, c = 0;
    double b1 = 0.09, b2 = 0.09*(1-c*q);
    double beta1 = 0.16, beta2 = 0.88, beta3 = 0.88;
    double db = 5.*pow(10,-5), dh = 5.*pow(10,-7);
    double alpha = 1./14, delta = 1./14;
    double tau = 1./14;
    double dt = 0.005;
    double tmax = 400.0;

    int rows = 3;
    int cols = 3;

    Town** Towns = new Town*[rows];
    for (int i = 0; i < rows; ++i) {
        Towns[i] = new Town[cols];
        for (int j = 0; j < cols; ++j) {
            Towns[i][j] = Town(all_state, pi_h, pi_b, pi_m, mu_h, mu_b, mu_m, q, c, b1, b2, beta1, beta2, beta3, db,
                dh, alpha, delta, tau, dt);
        }
    }

    Towns[2][2].setState(initial_state);

    //Uncomment for a simulation of a single town.
    Towns[2][2].run(tmax);

    // Uses Gaussian decay function to calculate how much each town should be infected based on distance.

    //Comment the following block out if running the Towns[2][2].run(tmax) command.
    /*double sigma = 10000;  // Adjust this value to control the spread. Higher = spreads faster
    //spreadInfection(Towns, rows, cols, sigma);
    std::ofstream outfile2;
    std::ofstream outfile3;
    outfile2.open("TownGridData.txt");
    outfile3.open("TownGridDataMATLAB.txt");
    outfile3 << "Time" << " " << "Town(0,0)" << " " << "Town(0,1)" << " " << "Town(0,2)" << " " << "Town(1,0)" << " " <<
        "Town(1,1)" << " " << "Town(1,2)" << " " << "Town(2,0)" << " " << "Town(2,1)" << " " << "Town(2,2)" << ":\n";
    for (int step = 0; step < 80000; ++step) {

        //spreadInfection(Towns, rows, cols, sigma);
        // Print grid state
        outfile2 << "Step " << step << ":\n";
        outfile3 << dt*step << " ";
        for (int i = 0; i < rows; ++i) {
            for (int j = 0; j < cols; ++j) {
                outfile2 << Towns[i][j].getInfectedMosquitoPercentage() << "\t";
                outfile3 << Towns[i][j].getInfectedMosquitoPercentage() << " ";
            }
            outfile2 << std::endl;
        }
        outfile3 << std::endl;

        spreadInfection(Towns, rows, cols, sigma);

        // Run simulation step for each town
        for (int i = 0; i < rows; ++i) {
            for (int j = 0; j < cols; ++j) {
                Towns[i][j].step();
            }
        }
    }*/

    for (int i = 0; i < rows; ++i) {
        for (int j = 0; j < cols; ++j) {
            Towns[i][j].~Town(); // Call destructor for each Town object
        }
        operator delete[](Towns[i]); // Free raw memory allocated for the row
    }
    delete[] Towns; // Free the array of pointers itself

    return 0;
}
