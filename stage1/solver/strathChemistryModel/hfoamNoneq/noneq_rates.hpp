#ifndef HFOAM_NONEQ_RATES_HPP
#define HFOAM_NONEQ_RATES_HPP

#include <array>
#include <cstddef>

// Independent kinetics only. This library has no OpenFOAM dependency and does
// not supply equilibrium thermodynamics, vibrational source terms, or CFD.
namespace hfoam_noneq {

enum class Species : std::size_t { H2, H, O2, O, OH, H2O, HO2, H2O2, N2 };
enum class Direction { Forward, Backward };
enum class Model { T, QCT, CVCV };
enum class QctFit { BroadFit, NearEquilibriumFit, PaperPiecewise };
enum class Units { CgsMol, SiMol, SiKmol };
enum class Range { Finite, Zero, Underflow, Overflow };
const std::size_t species_count = 9;
const std::size_t reaction_count = 19;

struct Reaction {
    int number;
    std::array<int, species_count> reactants, products;
    long double A, B, Ea_cal_mol;
    bool third_body;
    Model forward_model, backward_model;
    int forward_cvcv_species, backward_cvcv_species;
    long double backward_cvcv_Ea_cal_mol;
};

struct Exponentiated {
    double value;
    Range range;
};

struct Progress {
    int sign;                    // -1, 0, +1
    long double log_abs;         // -infinity for exact zero
    Exponentiated as_double() const;
};

// Distinct types prevent passing mol concentrations to the kmol interface.
struct MolPerM3 { std::array<double, species_count> values; };
struct KmolPerM3 { std::array<double, species_count> values; };
struct MolPerCm3 { std::array<double, species_count> values; };
struct LogThermalReverseMol { long double value; };
struct LogThermalReverseKmol { long double value; };
struct LogThermalReverseCgs { long double value; };

const Reaction& reaction(int number);
long double third_body_efficiency(int number, std::size_t i);
const char* species_name(Species species);
Species species_from_name(const char* name);
const char* model_name(Model model);
const char* range_name(Range range);
int kinetic_order(int number, Direction direction);
long double log_coefficient_conversion(int number, Direction direction,
                                      Units from, Units to);

// All public temperatures are in K. Coefficients are represented as logarithms
// so an overflowing efficiency does not invalidate a representable final rate.
long double thermal_forward_log_coefficient(int number, double T, Units units);
long double forward_log_coefficient(int number, double T, double Tv, Units units, QctFit fit = QctFit::PaperPiecewise);
long double backward_log_efficiency(int number, double T, double Tv);
long double cvcv_log_efficiency(double T, double Tv, Species active_species,
                               long double Ea_cal_mol);
long double qct_log_forward_coefficient(int number, double T, double Tv, QctFit fit = QctFit::PaperPiecewise);

// Host supplies log[k_f,thermal(T)/Kc(T)] in the NAMED concentration units.
// This is NOT log[k_f,nonequilibrium(T,Tv)/Kc(T)].
long double backward_log_coefficient_mol(int number, double T, double Tv,
                                       LogThermalReverseMol kb);
long double backward_log_coefficient_kmol(int number, double T, double Tv,
                                        LogThermalReverseKmol kb);
long double backward_log_coefficient_cgs(int number, double T, double Tv,
                                       LogThermalReverseCgs kb);

Progress reaction_progress_mol(int number, double T, double Tv,
                              const MolPerM3& c, LogThermalReverseMol kb, QctFit fit = QctFit::PaperPiecewise);
Progress reaction_progress_kmol(int number, double T, double Tv,
                               const KmolPerM3& c, LogThermalReverseKmol kb, QctFit fit = QctFit::PaperPiecewise);
Progress reaction_progress_cgs(int number, double T, double Tv,
                              const MolPerCm3& c, LogThermalReverseCgs kb, QctFit fit = QctFit::PaperPiecewise);

// Reports IEEE double range loss explicitly; never clamps a physical factor.
Exponentiated exponentiate(long double log_value);
long double log_nonnegative(double value);
std::array<int, 3> element_balance(int number);

} // namespace hfoam_noneq
#endif
