// =============================================================================
//  generator.cpp
//  Toy Monte Carlo event generator for   Z -> mu+ mu-   with detector smearing
// -----------------------------------------------------------------------------
//  For every event the program:
//    1. samples the Z boson mass from a Breit-Wigner distribution (60-120 GeV),
//    2. decays the Z (produced at rest) into a mu+ mu- pair, emitted isotropically,
//    3. smears each muon momentum with a Gaussian detector resolution,
//    4. writes the measured muon 4-momenta and charges to a CSV file.
//
//  Toy-model simplifications: the Z is produced at rest, it is unpolarised
//  (isotropic decay), and the detector only smears the size of the momentum
//  (muon directions are measured perfectly).
//
//  Units: natural units (hbar = c = 1). Energies, momenta and masses in GeV.
//
//  Compile:  g++ -std=c++17 -O2 -Wall -Wextra generator.cpp -o generator
//            (Visual Studio:  cl /std:c++17 /O2 /EHsc generator.cpp)
//  Run:      ./generator          (Windows: generator.exe)
// =============================================================================

#include <cmath>     // std::sqrt, std::sin, std::cos, std::fabs
#include <fstream>   // std::ofstream, to write the CSV file
#include <iomanip>   // std::fixed, std::scientific, std::setprecision
#include <iostream>  // std::cout, std::cerr
#include <random>    // std::mt19937 and the probability distributions
#include <string>    // std::string
#include <utility>   // std::pair, std::make_pair


// =============================================================================
//  class Muon
//  A muon described by its 4-momentum (E, px, py, pz) and its electric charge.
// =============================================================================
class Muon {
private:
    double E;     // energy                [GeV]
    double px;    // momentum x-component  [GeV]
    double py;    // momentum y-component  [GeV]
    double pz;    // momentum z-component  [GeV]
    int charge;   // electric charge in units of e: +1 (mu+) or -1 (mu-)

public:
    // Constructor: create a muon from its 4-momentum and its charge.
    Muon(double energy, double momentumX, double momentumY, double momentumZ, int electricCharge)
        : E(energy), px(momentumX), py(momentumY), pz(momentumZ), charge(electricCharge) {}

    // Getters: read-only access to the private data.
    double getE() const      { return E; }
    double getPx() const     { return px; }
    double getPy() const     { return py; }
    double getPz() const     { return pz; }
    int    getCharge() const { return charge; }

    // Detector smearing of the momentum.
    // Measurement model:  p_measured = scaleFactor * p_true   (same direction, new size).
    void applyMomentumSmearing(double scaleFactor, double muonMass) {
        px *= scaleFactor;
        py *= scaleFactor;
        pz *= scaleFactor;

        // Lorentz mass-shell relation:  E^2 = |p|^2 + m^2
        //   ->  E = sqrt(px^2 + py^2 + pz^2 + m_mu^2)
        // E is recomputed so that the smeared muon still has exactly the muon mass.
        E = std::sqrt(px * px + py * py + pz * pz + muonMass * muonMass);
    }
};


// =============================================================================
//  Helper function: invariant mass of a muon pair.
//
//  Special relativity: the squared length of the total 4-momentum P = p1 + p2
//  is the same in every reference frame (Lorentz invariant):
//      M^2 = (E1 + E2)^2 - |p1 + p2|^2
//  For the two muons from a Z decay, M is the mass of the parent Z boson.
// =============================================================================
double invariantMass(const Muon& mu1, const Muon& mu2) {
    double sumE  = mu1.getE()  + mu2.getE();
    double sumPx = mu1.getPx() + mu2.getPx();
    double sumPy = mu1.getPy() + mu2.getPy();
    double sumPz = mu1.getPz() + mu2.getPz();

    double massSquared = sumE * sumE - (sumPx * sumPx + sumPy * sumPy + sumPz * sumPz);

    // A tiny negative value can only come from rounding errors: treat it as zero.
    if (massSquared < 0.0) {
        massSquared = 0.0;
    }
    return std::sqrt(massSquared);
}


// =============================================================================
//  class ZBosonGenerator
//  Generates Z -> mu+ mu- events and writes them to a CSV file.
// =============================================================================
class ZBosonGenerator {
private:
    // ---- Physical constants (PDG values, natural units) ---------------------
    // "static constexpr" = one copy shared by the whole class, fixed at compile time.
    static constexpr double M_Z            = 91.1876;   // Z boson mass               [GeV]
    static constexpr double GAMMA_Z        = 2.4952;    // Z boson total decay width  [GeV]
    static constexpr double M_MU           = 0.10566;   // muon mass                  [GeV]
    static constexpr double SMEARING_SIGMA = 0.025;     // relative momentum resolution (2.5 %)

    // ---- Generator settings -------------------------------------------------
    static constexpr double MASS_MIN = 60.0;     // Z mass window, lower edge [GeV]
    static constexpr double MASS_MAX = 120.0;    // Z mass window, upper edge [GeV]
    static constexpr double PI       = 3.14159265358979323846;

    // ---- Random number engine -----------------------------------------------
    // Mersenne Twister pseudo-random number generator. The same seed always gives
    // the same sequence of events (on the same compiler) -> reproducible results.
    std::mt19937 rng;

    // ---- Monte Carlo "truth" of the most recent event (BEFORE smearing) -----
    // Real experiments keep this too, to compare generated and measured values.
    double lastTrueMass;
    std::pair<Muon, Muon> lastTrueMuons;   // first = mu+, second = mu-

    // -------------------------------------------------------------------------
    //  Draw one momentum scale factor for the detector smearing.
    //
    //  Gaussian detector resolution:  s ~ N(mean = 1, sigma = SMEARING_SIGMA),
    //  so that  p_measured = s * p_true  has a 2.5 % relative spread.
    //  s <= 0 would reverse or erase the momentum (unphysical), so such values
    //  are rejected and redrawn (with sigma = 0.025 this is a 40-sigma fluke).
    // -------------------------------------------------------------------------
    double sampleSmearingFactor() {
        std::normal_distribution<double> resolution(1.0, SMEARING_SIGMA);

        double scale;
        do {
            scale = resolution(rng);
        } while (scale <= 0.0);

        return scale;
    }

public:
    // Constructor: seed the random engine. The truth record holds placeholder
    // values until the first event is generated.
    ZBosonGenerator(unsigned int seed)
        : rng(seed),
          lastTrueMass(0.0),
          lastTrueMuons(Muon(0.0, 0.0, 0.0, 0.0, +1), Muon(0.0, 0.0, 0.0, 0.0, -1)) {}

    // Getters for the Monte Carlo truth of the most recent event.
    double getLastTrueMass() const                 { return lastTrueMass; }
    std::pair<Muon, Muon> getLastTrueMuons() const { return lastTrueMuons; }

    // -------------------------------------------------------------------------
    //  Sample the mass of one Z boson.
    //
    //  Heisenberg energy-time uncertainty (Delta E * Delta t ~ hbar): the Z only
    //  lives tau = hbar / Gamma_Z ~ 2.6e-25 s, so its mass is not sharp but spread
    //  around M_Z with full width at half maximum Gamma_Z. The line shape is the
    //  (non-relativistic) Breit-Wigner resonance:
    //
    //      f(M) = (1/pi) * (Gamma_Z/2) / [ (M - M_Z)^2 + (Gamma_Z/2)^2 ]
    //
    //  which is exactly a Cauchy distribution with location M_Z and scale Gamma_Z/2.
    //
    //  Rejection sampling: the Cauchy tails never end (they even reach M < 0), so
    //  any value outside 60 < M < 120 GeV is thrown away and redrawn. The kept
    //  values follow the Breit-Wigner shape inside the window (~97 % are kept).
    // -------------------------------------------------------------------------
    double sampleZMass() {
        std::cauchy_distribution<double> breitWigner(M_Z, GAMMA_Z / 2.0);

        double mass;
        do {
            mass = breitWigner(rng);
        } while (mass <= MASS_MIN || mass >= MASS_MAX);

        return mass;
    }

    // -------------------------------------------------------------------------
    //  Generate one complete event:  Z -> mu+ mu-,  then detector smearing.
    //  Returns the two MEASURED (smeared) muons: first = mu+, second = mu-.
    // -------------------------------------------------------------------------
    std::pair<Muon, Muon> generateEvent() {
        // ---- Step 1: Z mass of this event --------------------------------------
        double zMass = sampleZMass();

        // ---- Step 2: two-body decay in the Z rest frame ------------------------
        // Energy-momentum conservation: P_Z = p1 + p2, with P_Z = (M, 0, 0, 0) at rest
        //   ->  E1 + E2 = M   and   p1 = -p2   (the muons fly back to back).
        // Both muons have the same mass, so they share the energy equally:
        //   ->  E_mu = M / 2       (M = the Z mass sampled for THIS event)
        double muonEnergy = zMass / 2.0;

        // Lorentz mass-shell relation:  E^2 = p^2 + m^2   ->   p = sqrt(E^2 - m^2)
        // (always real, because M > 60 GeV is far above the threshold 2 * m_mu)
        double muonMomentum = std::sqrt(muonEnergy * muonEnergy - M_MU * M_MU);

        // ---- Step 3: isotropic direction of the mu+ ----------------------------
        // Solid angle element:  dOmega = sin(theta) dtheta dphi = d(cos theta) dphi
        // Isotropic = uniform in solid angle, so cos(theta) is uniform in [-1, 1] and
        // phi is uniform in [0, 2*pi]. (A uniform theta would wrongly crowd the poles.)
        std::uniform_real_distribution<double> uniformCosTheta(-1.0, 1.0);
        std::uniform_real_distribution<double> uniformPhi(0.0, 2.0 * PI);

        double cosTheta = uniformCosTheta(rng);
        double phi      = uniformPhi(rng);

        // Pythagorean identity: sin^2(theta) + cos^2(theta) = 1, with sin >= 0 on [0, pi]
        double sinTheta = std::sqrt(1.0 - cosTheta * cosTheta);

        // Spherical -> Cartesian components of the momentum vector:
        //   px = p sin(theta) cos(phi),   py = p sin(theta) sin(phi),   pz = p cos(theta)
        double px = muonMomentum * sinTheta * std::cos(phi);
        double py = muonMomentum * sinTheta * std::sin(phi);
        double pz = muonMomentum * cosTheta;

        // ---- Step 4: build the two muons ---------------------------------------
        // Charge conservation: Q(Z) = 0 = (+1) + (-1)  ->  one mu+ and one mu-.
        // Momentum conservation: the mu- gets exactly the opposite momentum, -p.
        Muon muPlus (muonEnergy,  px,  py,  pz, +1);
        Muon muMinus(muonEnergy, -px, -py, -pz, -1);

        // Save the Monte Carlo truth before the detector "measures" the muons.
        lastTrueMass  = zMass;
        lastTrueMuons = std::make_pair(muPlus, muMinus);

        // ---- Step 5: detector smearing -----------------------------------------
        // Each muon track is measured separately -> independent scale factors.
        muPlus.applyMomentumSmearing(sampleSmearingFactor(), M_MU);
        muMinus.applyMomentumSmearing(sampleSmearingFactor(), M_MU);

        return std::make_pair(muPlus, muMinus);
    }

    // -------------------------------------------------------------------------
    //  Generate numEvents events and write them to a CSV file, one per line.
    //  Muon 1 = mu+ (Q1 = +1), muon 2 = mu- (Q2 = -1).
    //  Returns true on success, false if the file could not be opened.
    // -------------------------------------------------------------------------
    bool runSimulation(int numEvents = 100000, const std::string& filename = "z_mumu_events.csv") {
        std::ofstream outFile(filename);
        if (!outFile) {
            std::cerr << "Error: could not open '" << filename << "' for writing.\n";
            return false;
        }

        // 6 decimals = 1 keV precision, far finer than the ~1 GeV detector resolution.
        outFile << std::fixed << std::setprecision(6);

        // Header line
        outFile << "E1,px1,py1,pz1,Q1,E2,px2,py2,pz2,Q2\n";

        for (int i = 0; i < numEvents; ++i) {
            std::pair<Muon, Muon> muons = generateEvent();
            const Muon& mu1 = muons.first;    // mu+
            const Muon& mu2 = muons.second;   // mu-

            // "\n" instead of std::endl: std::endl also flushes the buffer to the disk
            // after every line, which would make writing 100,000 lines much slower.
            outFile << mu1.getE()  << ',' << mu1.getPx() << ',' << mu1.getPy() << ','
                    << mu1.getPz() << ',' << mu1.getCharge() << ','
                    << mu2.getE()  << ',' << mu2.getPx() << ',' << mu2.getPy() << ','
                    << mu2.getPz() << ',' << mu2.getCharge() << "\n";
        }

        return true;
    }
};


// =============================================================================
//  main
// =============================================================================
int main() {
    // A fixed seed gives the same events on every run (reproducible results).
    // For different events on every run use:
    //     std::random_device rd;
    //     ZBosonGenerator generator(rd());
    ZBosonGenerator generator(42);

    // -------------------------------------------------------------------------
    //  1-event sanity check
    // -------------------------------------------------------------------------
    std::pair<Muon, Muon> measuredMuons = generator.generateEvent();      // after smearing
    std::pair<Muon, Muon> trueMuons     = generator.getLastTrueMuons();   // before smearing
    double trueMass = generator.getLastTrueMass();

    double massBefore = invariantMass(trueMuons.first, trueMuons.second);
    double massAfter  = invariantMass(measuredMuons.first, measuredMuons.second);

    // Before smearing, energy-momentum conservation holds exactly, so the
    // invariant mass of the muon pair must give back the true Z mass (rounding only).
    double differenceBefore = massBefore - trueMass;

    // After smearing, M is shifted by the detector resolution. For back-to-back
    // muons M = 2 * sqrt(p1 * p2) (muon mass neglected), so a 2.5 % resolution on
    // each momentum gives a typical shift of M * 0.025 / sqrt(2), i.e. about 1.6 GeV.
    double shiftAfter = massAfter - trueMass;

    std::cout << std::fixed << std::setprecision(6);
    std::cout << "============ Sanity check: one Z -> mu+ mu- event ============\n";
    std::cout << "1) True generated Z mass          : " << trueMass   << " GeV\n";
    std::cout << "2) Invariant mass BEFORE smearing : " << massBefore << " GeV\n";
    std::cout << "3) Invariant mass AFTER  smearing : " << massAfter  << " GeV\n";
    std::cout << "--------------------------------------------------------------\n";

    std::cout << std::scientific << std::setprecision(2);
    std::cout << "   (2) - (1) = " << differenceBefore << " GeV";
    if (std::fabs(differenceBefore) < 1e-6) {
        std::cout << "  -> OK, true mass recovered\n";
    } else {
        std::cout << "  -> WARNING: kinematics error!\n";
    }

    std::cout << std::fixed << std::setprecision(3);
    std::cout << "   (3) - (1) = " << shiftAfter << " GeV     -> detector resolution shift\n";
    std::cout << "==============================================================\n\n";

    // -------------------------------------------------------------------------
    //  Full simulation: 100,000 events written to a CSV file
    // -------------------------------------------------------------------------
    const int numEvents = 100000;
    const std::string outputFile = "z_mumu_events.csv";

    std::cout << "Generating " << numEvents << " events...\n";
    if (!generator.runSimulation(numEvents, outputFile)) {
        return 1;   // the CSV file could not be written
    }
    std::cout << "Done. Events written to " << outputFile << "\n";

    return 0;
}
