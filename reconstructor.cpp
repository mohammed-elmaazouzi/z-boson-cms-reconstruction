// =============================================================================
//  reconstructor.cpp
//  Z -> mu+ mu- reconstruction engine (Phase 2 of the project)
// -----------------------------------------------------------------------------
//  The SAME code, with the SAME cuts, reads both datasets, so the simulation and
//  the real data are treated identically (bias-free comparison):
//
//      z_mumu_events.csv  (Toy MC, written by generator.cpp)        -> mc_masses.csv
//      MuRun2010B.csv     (CMS 2010 data, CERN Open Data record 700) -> real_masses.csv
//
//  For every event (one line of the CSV file) the program:
//    1. reads the two muons (E, px, py, pz, Q), finding the columns by their NAME
//       in the header line (the two files do not have the same columns),
//    2. applies the selection cuts:  Q1 * Q2 = -1   and   60 <= M_mumu <= 120 GeV,
//    3. writes M_mumu, pT_mumu and the opening angle alpha_mumu of every selected
//       event to the output CSV.
//
//  Units: natural units (hbar = c = 1). Energies, momenta and masses in GeV.
//
//  Compile:  g++ -std=c++17 -O2 -Wall -Wextra reconstructor.cpp -o reconstructor
//  Run:      ./reconstructor          (Windows: reconstructor.exe)
//            z_mumu_events.csv and MuRun2010B.csv must be in the same folder.
// =============================================================================

#include <cmath>      // std::sqrt, std::fabs, std::isfinite
#include <fstream>    // std::ifstream, std::ofstream
#include <iomanip>    // std::fixed, std::scientific, std::setprecision
#include <iostream>   // std::cout, std::cerr
#include <sstream>    // std::stringstream (to split a line at the commas)
#include <stdexcept>  // std::exception (thrown by std::stod / std::stoi on bad text)
#include <string>     // std::string, std::getline, std::stod, std::stoi
#include <vector>     // std::vector


// =============================================================================
//  class Muon
//  A measured muon: its 4-momentum (E, px, py, pz) and its electric charge.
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
};


// =============================================================================
//  Invariant mass of the muon pair.
//
//  Special relativity: the squared length of the total 4-momentum P = p1 + p2 is
//  the same in every reference frame (Lorentz invariant):
//      M^2 = (E1 + E2)^2 - |p1 + p2|^2
//  So it gives the Z mass both for our Z at rest (Toy MC) and for the boosted
//  Z bosons produced in real LHC collisions.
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
//  Transverse momentum of the muon pair (= transverse momentum of the Z).
//
//  Momentum conservation: p(Z) = p1 + p2, and the transverse part (perpendicular
//  to the beam axis z) is   pT = sqrt( (px1 + px2)^2 + (py1 + py2)^2 ).
//  In the Toy MC the Z is at rest, so pT is close to 0 (only smearing). Real Z
//  bosons are produced with some pT (the "pT boost") -- the invariant mass does
//  not depend on it.
// =============================================================================
double pairTransverseMomentum(const Muon& mu1, const Muon& mu2) {
    double sumPx = mu1.getPx() + mu2.getPx();
    double sumPy = mu1.getPy() + mu2.getPy();
    return std::sqrt(sumPx * sumPx + sumPy * sumPy);
}


// =============================================================================
//  Opening angle alpha between the two muon momenta (3D, in the detector frame).
//
//  Dot product:   cos(alpha) = (p1 . p2) / (|p1| |p2|)
//  alpha = pi means the muons fly away exactly back-to-back. A cosmic-ray muon
//  that crosses the whole detector from top to bottom is reconstructed as TWO
//  tracks (one coming in, one going out) with opposite charges and alpha = pi.
//  A real Z is boosted, so its muons are almost never exactly back-to-back --
//  but the Toy MC Z decays at rest, so for it alpha = pi always.
// =============================================================================
double openingAngle(const Muon& mu1, const Muon& mu2) {
    double dot = mu1.getPx() * mu2.getPx() + mu1.getPy() * mu2.getPy() + mu1.getPz() * mu2.getPz();
    double p1 = std::sqrt(mu1.getPx() * mu1.getPx() + mu1.getPy() * mu1.getPy() + mu1.getPz() * mu1.getPz());
    double p2 = std::sqrt(mu2.getPx() * mu2.getPx() + mu2.getPy() * mu2.getPy() + mu2.getPz() * mu2.getPz());
    if (p1 == 0.0 || p2 == 0.0) {
        return 0.0;   // no direction for a muon at rest (never happens in practice)
    }
    double cosAlpha = dot / (p1 * p2);

    // Rounding errors can give 1.0000000001: keep cos(alpha) inside [-1, 1] for std::acos.
    if (cosAlpha > 1.0)  cosAlpha = 1.0;
    if (cosAlpha < -1.0) cosAlpha = -1.0;
    return std::acos(cosAlpha);
}


// =============================================================================
//  class DimuonReconstructor
//  Reads a dimuon CSV file, applies the selection cuts, writes the selected
//  invariant masses, and keeps statistics about what was selected.
// =============================================================================
class DimuonReconstructor {
private:
    // ---- Selection cuts -------------------------------------------------------
    static constexpr double MASS_MIN = 60.0;    // Z mass window, lower edge [GeV]
    static constexpr double MASS_MAX = 120.0;   // Z mass window, upper edge [GeV]

    // ---- Back-to-back pairs (only counted here, NOT cut) ------------------------
    // pi - alpha < 0.02 rad (alpha > 178.9 degrees): topology of a cosmic-ray muon.
    static constexpr double PI = 3.14159265358979323846;
    static constexpr double BACK_TO_BACK_LIMIT = 0.02;   // [rad]

    // ---- Column positions in the input file (found from its header line) -------
    int colE1, colPx1, colPy1, colPz1, colQ1;
    int colE2, colPx2, colPy2, colPz2, colQ2;
    int colFileMass;       // CMS files also give the mass computed by CMS ("M"); -1 if absent
    int lastNeededColumn;  // highest column position we need on every line

    // ---- Statistics of the last processed file --------------------------------
    std::string inputName, outputName;
    long eventsRead;       // event lines read
    long badLines;         // lines that could not be read (missing or invalid numbers)
    long sameChargeInWindow;   // same-charge pairs with 60 <= M <= 120 GeV (fake background)
    long oppositeCharge;   // events passing cut 1: Q1 * Q2 = -1
    long belowWindow;      // opposite-charge events with M < 60 GeV
    long aboveWindow;      // opposite-charge events with M > 120 GeV
    long selected;         // events passing both cuts
    long backToBack;       // selected events with pi - alpha < BACK_TO_BACK_LIMIT
    double sumMass, sumMassSquared, minMass, maxMass;   // selected events only
    double maxDifferenceWithFile;                       // |our M - CMS M|, selected events

    // Remove spaces, tabs and '\r' at both ends of a text
    // (the CMS header really contains "px1 " with a trailing space!).
    static std::string trim(const std::string& text) {
        const std::string blanks = " \t\r\n";
        size_t first = text.find_first_not_of(blanks);
        if (first == std::string::npos) {
            return "";
        }
        size_t last = text.find_last_not_of(blanks);
        return text.substr(first, last - first + 1);
    }

    // Split one CSV line at the commas:  "a, b,c"  ->  {"a", "b", "c"}
    static std::vector<std::string> splitLine(const std::string& line) {
        std::vector<std::string> fields;
        std::stringstream stream(line);
        std::string field;
        while (std::getline(stream, field, ',')) {
            fields.push_back(trim(field));
        }
        return fields;
    }

    // Position of a column name in the header, or -1 if the column is missing.
    static int findColumn(const std::vector<std::string>& header, const std::string& name) {
        for (size_t i = 0; i < header.size(); ++i) {
            if (header[i] == name) {
                return static_cast<int>(i);
            }
        }
        return -1;
    }

    // Convert a text to a number. Returns false if the text is not a valid, finite number.
    // std::stod ("string to double") throws an exception when the text is not a number.
    static bool toNumber(const std::string& text, double& value) {
        try {
            size_t used = 0;
            value = std::stod(text, &used);
            return used == text.size() && std::isfinite(value);   // whole text used, no nan/inf
        } catch (const std::exception&) {
            return false;
        }
    }

    // Same for an integer (the charges Q1 and Q2), with std::stoi ("string to int").
    static bool toInteger(const std::string& text, int& value) {
        try {
            size_t used = 0;
            value = std::stoi(text, &used);
            return used == text.size();
        } catch (const std::exception&) {
            return false;
        }
    }

    // Find the 10 columns we need from the header line. Returns false if one is missing.
    bool readHeader(const std::string& headerLine) {
        std::vector<std::string> header = splitLine(headerLine);

        colE1  = findColumn(header, "E1");
        colPx1 = findColumn(header, "px1");
        colPy1 = findColumn(header, "py1");
        colPz1 = findColumn(header, "pz1");
        colQ1  = findColumn(header, "Q1");
        colE2  = findColumn(header, "E2");
        colPx2 = findColumn(header, "px2");
        colPy2 = findColumn(header, "py2");
        colPz2 = findColumn(header, "pz2");
        colQ2  = findColumn(header, "Q2");
        colFileMass = findColumn(header, "M");   // optional

        int needed[10] = {colE1, colPx1, colPy1, colPz1, colQ1, colE2, colPx2, colPy2, colPz2, colQ2};
        lastNeededColumn = 0;
        for (int k = 0; k < 10; ++k) {
            if (needed[k] < 0) {
                std::cerr << "Error: '" << inputName << "' is missing one of the columns "
                          << "E1,px1,py1,pz1,Q1,E2,px2,py2,pz2,Q2.\n";
                return false;
            }
            if (needed[k] > lastNeededColumn) {
                lastNeededColumn = needed[k];
            }
        }
        return true;
    }

    void resetStatistics() {
        eventsRead = badLines = sameChargeInWindow = 0;
        oppositeCharge = belowWindow = aboveWindow = selected = backToBack = 0;
        sumMass = sumMassSquared = 0.0;
        minMass = 1.0e9;
        maxMass = -1.0e9;
        maxDifferenceWithFile = 0.0;
    }

public:
    // Constructor: no column known yet, all counters at zero.
    DimuonReconstructor()
        : colE1(-1), colPx1(-1), colPy1(-1), colPz1(-1), colQ1(-1),
          colE2(-1), colPx2(-1), colPy2(-1), colPz2(-1), colQ2(-1),
          colFileMass(-1), lastNeededColumn(0) {
        resetStatistics();
    }

    // -------------------------------------------------------------------------
    //  Read inputFile, apply the cuts, write the selected events to outputFile.
    //  Returns false if a file cannot be opened or the header is not usable.
    // -------------------------------------------------------------------------
    bool process(const std::string& inputFile, const std::string& outputFile) {
        inputName  = inputFile;
        outputName = outputFile;
        resetStatistics();

        std::ifstream in(inputFile);
        if (!in) {
            std::cerr << "Error: could not open '" << inputFile << "'.\n";
            return false;
        }

        std::string line;
        if (!std::getline(in, line) || !readHeader(line)) {
            return false;
        }

        std::ofstream out(outputFile);
        if (!out) {
            std::cerr << "Error: could not open '" << outputFile << "' for writing.\n";
            return false;
        }
        out << std::fixed << std::setprecision(6);
        out << "M_mumu,pT_mumu,alpha_mumu\n";

        while (std::getline(in, line)) {
            if (trim(line).empty()) {
                continue;   // ignore empty lines
            }
            ++eventsRead;

            // ---- Read the two muons of this event -------------------------------
            std::vector<std::string> fields = splitLine(line);
            if (static_cast<int>(fields.size()) <= lastNeededColumn) {
                ++badLines;
                continue;
            }

            double E1 = 0.0, px1 = 0.0, py1 = 0.0, pz1 = 0.0;
            double E2 = 0.0, px2 = 0.0, py2 = 0.0, pz2 = 0.0;
            int Q1 = 0, Q2 = 0;
            bool ok = toNumber(fields[colE1], E1)  && toNumber(fields[colPx1], px1)
                   && toNumber(fields[colPy1], py1) && toNumber(fields[colPz1], pz1)
                   && toInteger(fields[colQ1], Q1)
                   && toNumber(fields[colE2], E2)  && toNumber(fields[colPx2], px2)
                   && toNumber(fields[colPy2], py2) && toNumber(fields[colPz2], pz2)
                   && toInteger(fields[colQ2], Q2);
            if (!ok) {
                ++badLines;
                continue;
            }

            Muon mu1(E1, px1, py1, pz1, Q1);
            Muon mu2(E2, px2, py2, pz2, Q2);

            // ---- Invariant mass of the pair ---------------------------------------
            double mass = invariantMass(mu1, mu2);
            bool insideWindow = (mass >= MASS_MIN && mass <= MASS_MAX);

            // ---- Cut 1: charge conservation ---------------------------------------
            // The Z is electrically neutral: Q(Z) = 0 = Q1 + Q2, so the two muons must
            // have opposite charges,  Q1 * Q2 = -1  (removes same-sign mu+mu+ / mu-mu- pairs).
            // Same-sign pairs inside the mass window cannot come from a Z: they measure
            // the background of fake or random muon pairs, so we count them.
            if (mu1.getCharge() * mu2.getCharge() != -1) {
                if (insideWindow) {
                    ++sameChargeInWindow;
                }
                continue;
            }
            ++oppositeCharge;

            // ---- Cut 2: Z mass window  60 <= M_mumu <= 120 GeV ----------------------
            // Keeps the Z resonance and removes lighter dimuon sources (J/psi, Upsilon...).
            if (mass < MASS_MIN) {
                ++belowWindow;
                continue;
            }
            if (mass > MASS_MAX) {
                ++aboveWindow;
                continue;
            }

            // ---- Selected event: statistics and output ----------------------------
            ++selected;
            sumMass += mass;
            sumMassSquared += mass * mass;
            if (mass < minMass) minMass = mass;
            if (mass > maxMass) maxMass = mass;

            // Cross-check: the CMS file also gives the mass computed by CMS ("M").
            double fileMass = 0.0;
            if (colFileMass >= 0 && colFileMass < static_cast<int>(fields.size())
                && toNumber(fields[colFileMass], fileMass)) {
                double difference = std::fabs(mass - fileMass);
                if (difference > maxDifferenceWithFile) {
                    maxDifferenceWithFile = difference;
                }
            }

            double alpha = openingAngle(mu1, mu2);
            if (PI - alpha < BACK_TO_BACK_LIMIT) {
                ++backToBack;
            }

            out << mass << ',' << pairTransverseMomentum(mu1, mu2) << ',' << alpha << "\n";
        }
        return true;
    }

    // Print what happened to the events of the last processed file.
    void printSummary() const {
        long sameCharge = eventsRead - badLines - oppositeCharge;

        std::cout << "=== " << inputName << " ===\n";
        std::cout << "Events read                          : " << eventsRead << "\n";
        std::cout << "Unreadable lines                     : " << badLines << "\n";
        std::cout << "Same-charge pairs (rejected)         : " << sameCharge << "\n";
        std::cout << "   ... with 60 <= M <= 120 GeV       : " << sameChargeInWindow
                  << "   (fake-pair background estimate)\n";
        std::cout << "Opposite-charge pairs (Q1*Q2 = -1)   : " << oppositeCharge << "\n";
        std::cout << "   ... with M < 60 GeV  (rejected)   : " << belowWindow << "\n";
        std::cout << "   ... with M > 120 GeV (rejected)   : " << aboveWindow << "\n";
        std::cout << "SELECTED (both cuts)                 : " << selected;
        if (eventsRead > 0) {
            std::cout << std::fixed << std::setprecision(1)
                      << "  (" << 100.0 * selected / eventsRead << " % of the events)";
        }
        std::cout << "\n";

        if (selected > 0) {
            // Mean and RMS (standard deviation):  RMS^2 = <M^2> - <M>^2
            double mean = sumMass / selected;
            double rms  = std::sqrt(sumMassSquared / selected - mean * mean);
            std::cout << std::fixed << std::setprecision(3);
            std::cout << "Selected M_mumu: mean = " << mean << " GeV, RMS = " << rms
                      << " GeV, range = [" << minMass << ", " << maxMass << "] GeV\n";
            std::cout << "Selected and back-to-back (alpha > pi - " << std::setprecision(2)
                      << BACK_TO_BACK_LIMIT << " rad): " << backToBack << std::setprecision(1)
                      << "  (" << 100.0 * backToBack / selected
                      << " %; cosmic-muon topology -- also every Z produced at rest)\n";
        }
        if (colFileMass >= 0 && selected > 0) {
            std::cout << std::scientific << std::setprecision(2);
            std::cout << "Cross-check with the file's own M column: max |difference| = "
                      << maxDifferenceWithFile << " GeV\n";
        }
        std::cout << "-> selected events written to " << outputName << "\n\n";
    }
};


// =============================================================================
//  main: run the SAME reconstruction on the simulation and on the real data
// =============================================================================
int main() {
    DimuonReconstructor reconstructor;

    // Branch 1: synthetic data (Toy Monte Carlo from generator.cpp)
    bool mcOk = reconstructor.process("z_mumu_events.csv", "mc_masses.csv");
    if (mcOk) {
        reconstructor.printSummary();
    }

    // Branch 2: real data (CMS detector, 2010, CERN Open Data record 700)
    bool dataOk = reconstructor.process("MuRun2010B.csv", "real_masses.csv");
    if (dataOk) {
        reconstructor.printSummary();
    }

    if (mcOk && dataOk) {
        return 0;
    }
    return 1;
}
